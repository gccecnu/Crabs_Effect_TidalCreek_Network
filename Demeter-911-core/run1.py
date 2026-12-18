"""Demeter v8p2r0 on TELEMAC 9.1.1. Run with python -u run.py 4."""

import argparse
import os
import shutil
import subprocess
import sys
import traceback
from contextlib import chdir, contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.interpolate import griddata

from demeter import ca2tel, cellular_automaton, tel2ca, telemac
from demeter import cellular_automaton_functions as fct


################################################################################
# Global parameters.
################################################################################

CASE = Path(__file__).resolve().parent
OUTPUT = CASE / 'output1'
LOG = OUTPUT / 'run.log'
NYEAR = 100

# Telemac (hydro-morphodynamics).
TR = 5                                  # Tidal range (m)
X0 = [-2000, -1000, 2000]
B0 = [-TR, -.5 * TR, .25 * TR]          # Initial topography (m)
R0 = -.5 * TR                           # Rigid bed level (m)
NR = TR / 10                            # Bottom noise range (m)
RHO = 500                               # Dry bulk density (kg/m3)
NU = 100                                # Soil diffusivity (m2/yr)
NU_DT = 1                               # Relative diffusion time step
N = 1                                   # Tides per morphological year
PERIOD = (12 * 60 + 25) * 60            # Tidal period (s)
SLRR = .005                             # Sea level rise (m/yr)
TAUC = .3                               # Critical shear stress (Pa)

# Cellular automaton (vegetation dynamics).
DX = 5                                  # Grid spacing (m)
P = 1e-2                                # Establishment probability
Q = 1                                   # Die-back probability
R = 2                                   # Lateral expansion (m/yr)
CA_NYEAR = 5                            # CA output interval (yr)

# Thresholds for establishment, die-back and lateral expansion.
TH50 = [.3, .4, .35]
TH95 = [.25, .45, .3]
JB50 = [.03, .04, .035]
JB95 = [.02, .05, .025]
TD50 = [.2, .3, .35]
TD95 = [.15, .35, .3]

################################################################################
# Pre-processing.
################################################################################

def initial_conditions():
    np.random.seed(0)
    tel = telemac.Telemac('TIGER_2km_50m.slf')
    coarse = telemac.Telemac('TIGER_2km_200m.slf')

    # Interpolate coarse-grid noise onto the initial bed.
    b = np.interp(tel.x, X0, B0).reshape(1, -1)
    noise = NR * (np.random.random(coarse.npoin) - .5)
    b += griddata((coarse.x, coarse.y), noise, (tel.x, tel.y))
    r = np.minimum(b, R0)

    tel.add_times([0])
    tel.add_parameter(RHO, 'layers mud concentration')
    for name in ('velocity u', 'velocity v', 'free surface'):
        tel.add_variable(np.zeros_like(b), name)
    tel.add_variable(b, 'bottom')
    tel.add_variable(np.zeros((1, 1, tel.npoin)), 'coh sediment')
    tel.add_variable(r, 'rigid bed')
    tel.add_variable(((b - r) * RHO).reshape(1, 1, 1, -1), 'mass mud')
    for name in ('hydroperiod', 'exceeding bottom shear impulse', 'coverage'):
        tel.add_variable(np.zeros_like(b), name)

    # Both solvers read this file at the start of the first tide.
    tel.export('tmp.slf', step=-1)
    return tel


def run_tide(tel, nproc):
    driver = Path(os.environ['HOMETEL']) / 'scripts/python3/telemac2d.py'
    subprocess.run([sys.executable, '-u', str(driver), 't2d_input.cas',
                    f'--ncsize={nproc}'], check=True)

    t2d = telemac.Telemac('out_t2d.slf', step=-1)
    gai = telemac.Telemac('out_gai.slf', step=-1,
                          vnames=['rigid bed', 'lay1 mass mud1'])
    for model, fields in [(t2d, ('u', 'v', 's', 'b', 't', 'th', 'jb', 'cov')),
                          (gai, ('r', 'm'))]:
        for name in fields:
            values = getattr(model, name)
            if values is None or not np.isfinite(values).all():
                raise ValueError(f'Invalid result field: {name}')
    if not np.array_equal(t2d.cov[-1], tel.cov[-1].astype(np.float32)):
        raise ValueError('COV changed during tide or was not restored')
    if t2d.times[-1] != tel.times[-1] + PERIOD:
        raise ValueError('Incomplete tide or incorrect restart time')
    return t2d, gai


################################################################################
# Main loop.
################################################################################

@contextmanager
def progress_only():
    # Redirect file descriptors so MPI and METIS also inherit the log.
    # Keep the original terminal available for progress and restore it on error.
    sys.stdout.flush()
    sys.stderr.flush()
    with LOG.open('w', encoding='utf-8') as log, os.fdopen(os.dup(1), 'w') as terminal:
        original_err = os.dup(2)
        try:
            os.dup2(log.fileno(), 1)
            os.dup2(log.fileno(), 2)
            yield terminal, log
        except Exception:
            traceback.print_exc(file=log)
            raise
        finally:
            sys.stdout.flush()
            sys.stderr.flush()
            os.dup2(terminal.fileno(), 1)
            os.dup2(original_err, 2)
            os.close(original_err)


def run(nproc, tide_only, terminal, log):
    def progress(year, tide):
        years, tides = (1, 1) if tide_only else (NYEAR, N)
        line = f'Year {year}/{years}'
        print(line, file=terminal, flush=True)
        print(line, file=log, flush=True)

    tel = initial_conditions()
    if tide_only:
        progress(1, 1)
        run_tide(tel, nproc)
        for name in ('out_t2d.slf', 'out_gai.slf'):
            Path(name).replace(OUTPUT / name)
        return

    vnames = ['bottom', 'hydroperiod', 'ebs impulse', 'coverage']
    tel_out = telemac.Telemac('tmp.slf', vnames=vnames)

    x0, y0 = tel.x.min() + .5 * DX, tel.y.min() + .5 * DX
    nx, ny = int(np.ptp(tel.x) / DX), int(np.ptp(tel.y) / DX)
    ca = cellular_automaton.CellularAutomaton(x0, y0, nx, ny, DX)
    ca_out = cellular_automaton.CellularAutomaton(x0, y0, nx, ny, DX)
    for model in (ca, ca_out):
        model.append_times(0)
        model.append_state(np.zeros((nx, ny)))
    ca_nt = cellular_automaton.number_iterations(R, DX)

    for year in range(NYEAR):
        tel.reset_variable('hydroperiod')
        tel.reset_variable('exceeding bottom shear impulse')

        # Telemac and GAIA.
        for i in range(N):
            progress(year + 1, i + 1)
            if year or i:
                tel.export('tmp.slf', step=-1)
            t2d, gai = run_tide(tel, nproc)

            tel.append_times(t2d.times[-1])
            tel.append_variable(t2d.u, 'velocity u')
            tel.append_variable(t2d.v, 'velocity v')
            tel.append_variable(t2d.s, 'free surface')
            tel.append_variable(t2d.b, 'bottom')
            tel.append_variable(t2d.t, 'coh sediment')
            tel.append_variable(gai.r, 'rigid bed')
            tel.append_variable(gai.m, 'mass mud')
            tel.append_variable(t2d.th, 'hydroperiod')
            tel.append_variable(t2d.jb, 'exceeding bottom shear impulse')

            tel.diffuse_bottom(NU, NU_DT, t=1 / N, nproc=nproc)
            tel.s[-1, :] += SLRR / N
            if i < N - 1:
                tel.append_variable(tel.cov, 'coverage')
            tel.remove_time_step()

            # Only the final tide is needed after the coupled simulation.
            if (year, i) != (NYEAR - 1, N - 1):
                Path('out_t2d.slf').unlink()
                Path('out_gai.slf').unlink()

        tel_out.append_times(tel.times[-1])
        tel_out.append_variable(tel.b[-1:], 'bottom')
        tel_out.append_variable(tel.th[-1:], 'hydroperiod')
        tel_out.append_variable(tel.jb[-1:], 'exceeding bottom shear impulse')

        # Telemac to cellular automaton.
        th = tel2ca.interpolation(tel.x, tel.y, tel.th[-1] / (N * PERIOD),
                                  tel.tri, ca.x, ca.y, nproc=nproc)
        jb = tel2ca.interpolation(tel.x, tel.y, tel.jb[-1] / (TAUC * N * PERIOD),
                                  tel.tri, ca.x, ca.y, nproc=nproc)
        td = th

        # Establishment, die-back and lateral expansion.
        p_est = (P * fct.step_tanh(th, TH50[0], TH95[0])
                   * fct.step_tanh(jb, JB50[0], JB95[0])
                   * fct.step_tanh(td, TD50[0], TD95[0]))
        p_die = Q * (1 - (1 - fct.step_tanh(th, TH50[1], TH95[1]))
                       * (1 - fct.step_tanh(jb, JB50[1], JB95[1]))
                       * (1 - fct.step_tanh(td, TD50[1], TD95[1])))
        r_exp = (R * fct.step_tanh(th, TH50[2], TH95[2])
                   * fct.step_tanh(jb, JB50[2], JB95[2])
                   * fct.step_tanh(td, TD50[2], TD95[2]))
        ca.update_probabilities(p_est, p_die, r_exp)
        ca.run(ca_nt, nproc=nproc)
        ca.append_times(year + 1)
        ca.remove_time_step()
        if (year + 1) % CA_NYEAR == 0:
            ca_out.append_times(ca.times[-1])
            ca_out.append_state(ca.state[-1])

        # Cellular automaton to Telemac.
        cov = ca2tel.voronoi_coverage(ca.x, ca.y, ca.state[-1], tel.x, tel.y,
                                      tel.tri, nproc=nproc).reshape(1, -1)
        tel.append_variable(cov, 'coverage')
        tel_out.append_variable(cov, 'coverage')

    # Finalization. Finish all exports before replacing previous results.
    tel_out.export('out_tel.slf')
    ca_out.export('out_ca.bin')
    Path('out_tel.slf').replace(OUTPUT / 'out_tel.slf')
    Path('out_ca.bin').replace(OUTPUT / 'out_ca.bin')
    Path('out_t2d.slf').replace(OUTPUT / 'last_t2d.slf')
    Path('out_gai.slf').replace(OUTPUT / 'last_gai.slf')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('nproc', type=int, help='Number of MPI processes')
    parser.add_argument('--tide-only', action='store_true', help='Run one tide')
    args = parser.parse_args()
    if args.nproc < 1:
        parser.error('nproc must be positive')

    # The CAS files and Demeter use relative paths. Keep scratch files private
    # to this run, even when launched from a different working directory.
    OUTPUT.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=OUTPUT) as work, chdir(work):
        for name in ('t2d_input.cas', 'gai_input.cas', 'TIGER_2km_50m.cli',
                     'TIGER_2km_50m.slf', 'TIGER_2km_200m.slf'):
            shutil.copyfile(CASE / name, name)
        for name in ('user_t2d', 'user_gai'):
            shutil.copytree(CASE / name, name)
        try:
            with progress_only() as (terminal, log):
                run(args.nproc, args.tide_only, terminal, log)
        except Exception as exc:
            raise SystemExit(f'Run failed: {exc}\nSee {LOG}') from exc
