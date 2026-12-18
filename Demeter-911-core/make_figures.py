"""From the case directory, run python make_figures.py after loading env.ps1."""
from pathlib import Path
import base64
import csv
import io
import json
import numpy as np
from PIL import Image
from scipy.sparse import csr_matrix
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from matplotlib.colors import LinearSegmentedColormap, Normalize, FuncNorm, ListedColormap
from matplotlib.ticker import MaxNLocator
from demeter.telemac import Telemac
from demeter.cellular_automaton import CellularAutomaton
from runpy import run_path
params = run_path(str(Path(__file__).with_name('run.py')))
PERIOD, SLRR, TAUC, N = (params[k] for k in ('PERIOD', 'SLRR', 'TAUC', 'N'))

ROOT = Path(__file__).resolve().parent / 'output1'
DEST = ROOT / 'figures'
DEST.mkdir(exist_ok=True)
mpl.rcParams.update({'font.family': ['Microsoft YaHei', 'DejaVu Sans'],
                     'axes.unicode_minus': False, 'text.color': '#142f40',
                     'axes.labelcolor': '#456273', 'axes.edgecolor': '#a5bac3',
                     'xtick.color': '#456273', 'ytick.color': '#456273',
                     'font.size': 10, 'axes.titlesize': 13, 'axes.titleweight': 'bold'})
tel = Telemac(str(ROOT/'out_tel.slf'))
ca = CellularAutomaton.from_file(str(ROOT/'out_ca.bin'))
t2 = Telemac(str(ROOT/'last_t2d.slf'))
ga = Telemac(str(ROOT/'last_gai.slf'))
years = np.arange(len(tel.times))
end = int(years[-1])
if not np.array_equal(tel.times, years*N*PERIOD):
    raise ValueError('Check run.py N and PERIOD against out_tel.slf')
if not np.array_equal(ca.times, np.asarray(ca.times, int)) or ca.times[-1] > end:
    raise ValueError('Expected CA times in years from the current run.py')
for m in (t2, ga):
    if m.times[-1] != tel.times[-1] or not (np.array_equal(m.x,tel.x) and np.array_equal(m.y,tel.y)):
        raise ValueError('Last tide and annual files do not match')

# Use the actual SELAFIN triangles for area weights and spatial interpolation.
x, y, tri = tel.x, tel.y, tel.tri
extent = [x.min(), x.max(), y.min(), y.max()]
i, j, k = tri.T
cross = (x[j]-x[i])*(y[k]-y[i]) - (y[j]-y[i])*(x[k]-x[i])
weight = np.bincount(tri.ravel(), np.repeat(abs(cross)/6,3), minlength=len(x))
area = weight.sum()
weight /= area
W, H = 800, 400
xx, yy = np.meshgrid(x.min()+(np.arange(W)+.5)*np.ptp(x)/W,
                     y.max()-(np.arange(H)+.5)*np.ptp(y)/H)
idx = Triangulation(x,y,tri).get_trifinder()(xx,yy).ravel()
if np.any(idx < 0):
    raise ValueError('The case mesh must span the rectangular plot')
i, j, k = tri[idx].T
u, v = xx.ravel()-x[i], yy.ravel()-y[i]
b = (u*(y[k]-y[i])-v*(x[k]-x[i]))/cross[idx]
c = (v*(x[j]-x[i])-u*(y[j]-y[i]))/cross[idx]
interp = csr_matrix((np.column_stack([1-b-c,b,c]).ravel(),tri[idx].ravel(),
                     np.arange(0,3*H*W+1,3)),shape=(H*W,len(x)))

def cmap(colors):
    return LinearSegmentedColormap.from_list('field',colors.split())

bed = cmap('#06284b #125588 #339cb1 #9ddacb #f3ebc5 #d6a368 #8a502d')
green = cmap('#f6f4e8 #d4e9b4 #88c893 #389975 #096252 #003d38')
blue = cmap('#f7f4e5 #c4e2d8 #67bacb #3087b5 #165285 #102b50')
delta = cmap('#9f3d24 #e2985a #fcf8e9 #82c9bf #157674 #093750')
purple = cmap('#f7f4ec #e6d3ea #be8ab5 #8a4488 #4d2267 #210e38')
binary = ListedColormap(['#f2efe0','#04735b'])
norm100 = Normalize(0,100)
z = tel.b - SLRR*years[:,None]
dz = tel.b - tel.b[0]
th = tel.th*100/(N*PERIOD)
jb = tel.jb*100/(TAUC*N*PERIOD)
cov = tel.cov*100
ca_area = np.count_nonzero(ca.state,axis=(1,2))*ca.dx**2/1e6
ca_years = np.asarray(ca.times, int)
if not np.isclose(ca.state.shape[1]*ca.state.shape[2]*ca.dx**2, area):
    raise ValueError('CA and mesh extents differ')
# Fixed colour limits over time. JB spans several orders of magnitude.
lo, hi = np.floor(z.min()), np.ceil(z.max())
limit = max(1,np.ceil(abs(dz).max()))
jb_hi = max(1,np.ceil(jb.max()/10)*10)
jb_norm = FuncNorm((np.log1p,np.expm1),vmin=0,vmax=jb_hi)
fields = [
 ('相对床面高程','m',z,bed,Normalize(lo,hi),'床面高程减去当年累计海平面上升量，参考面为当年平均海平面。'),
 ('累计床面变化','m',dz,delta,Normalize(-limit,limit),'相对第 0 年的床面高程变化。棕色表示降低，青色表示升高。'),
 ('淹水时间占比','%',th,blue,norm100,'水深超过 0.1 m 的时间占模拟潮周期的百分比。'),
 ('植被覆盖率','%',cov,green,norm100,'元胞植被状态映射到水动力网格后的覆盖率。'),
 ('归一化超临界底剪切冲量','%',jb,purple,jb_norm,'JB 除以临界剪切应力与潮周期时长的乘积，再乘 100。色阶采用 log(1+x)，数值可超过 100%。'),
 ('植被元胞分布','',ca.state,binary,Normalize(0,1),'深绿表示有植被，浅色表示无植被。按元胞实际保存年份显示。')]
def raster(n, step):
    if n == 5:
        return ca.state[step].T[::-1]
    return (interp @ fields[n][2][step]).reshape(H,W)

with (DEST/'annual.csv').open('w',encoding='utf-8-sig',newline='') as f:
    out=csv.writer(f)
    out.writerow(['模拟年','平均床面高程_m','平均相对高程_m','平均床面变化_m','平均淹水占比_pct',
                  '平均归一化JB_pct','平均覆盖率_pct','CA植被面积_km2','CA植被比例_pct'])
    saved=dict(zip(ca_years,ca_area))
    for a in years:
        out.writerow([a,tel.b[a]@weight,z[a]@weight,dz[a]@weight,th[a]@weight if a else '',
                      jb[a]@weight if a else '',cov[a]@weight,saved.get(a,''),
                      1e8*saved[a]/area if a in saved else ''])

def encode(pixels):
    buf=io.BytesIO()
    pixels.save(buf,format='PNG',compress_level=3)
    return base64.b64encode(buf.getvalue()).decode('ascii')

def panel(ax, title, unit, image, colors, norm, kind=None):
    im=ax.imshow(image,extent=extent,origin='upper',cmap=colors,norm=norm,interpolation='nearest')
    ax.set_title(title,loc='left',pad=8)
    ax.set_xticks(np.linspace(x.min(),x.max(),5))
    ax.set_yticks(np.linspace(y.min(),y.max(),5))
    ax.tick_params(labelsize=8,length=2)
    cb=ax.figure.colorbar(im,ax=ax,orientation='horizontal',pad=.10,aspect=45,shrink=.96)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8,length=2)
    if kind==5:
        cb.set_ticks([.25,.75],labels=['无植被','有植被'])
    elif kind==4:
        cb.set_ticks([p for p in [0,1,3,10,30,100] if p<=jb_hi])
    else:
        cb.locator=MaxNLocator(6)
        cb.update_ticks()
    if unit:
        cb.ax.set_title(unit,x=1.055,y=-.25,fontsize=9,pad=0)

def sheet(title,subtitle,rows):
    fig,ax=plt.subplots(rows,2,figsize=(13.2,rows*4.05+1.60))
    fig.subplots_adjust(left=.065,right=.97,top=1-1.38/fig.get_figheight(),
                        bottom=.50/fig.get_figheight(),hspace=.20,wspace=.20)
    fig.text(.065,1-.42/fig.get_figheight(),title,fontsize=20,weight='bold')
    fig.text(.065,1-.70/fig.get_figheight(),subtitle,fontsize=10,color='#496c75')
    return fig,ax.ravel()

def save(fig, name):
    fig.savefig(DEST/name,dpi=180,facecolor='white',bbox_inches='tight',pad_inches=.22)
    plt.close(fig)

fig,axes=sheet(f'Demeter    /    第 {end} 年的地形与植被',
               '平面坐标 X、Y 单位为 m    ·    高程以当年平均海平面为基准    ·    床面变化以初始地形为基准    ·    冲量使用非线性色阶',3)
for n,ax in enumerate(axes):
    name,unit,data,colors,norm,_=fields[n]
    if n==5:
        name+=f'   /   第 {ca_years[-1]} 年'
    panel(ax,name,unit,raster(n,-1),colors,norm,n)
save(fig,'overview.png')

fig,axes=sheet(f'第 {end} 年    /    最后一个潮周期的终点',
               '平面坐标 X、Y 单位为 m    ·    潮末瞬时状态，早于年度地形扩散和植被更新    ·    水深取非负值',2)
for ax,(name,unit,data,colors) in zip(axes,[
        ('水深','m',np.maximum(0,t2.s[-1]-t2.b[-1]),blue),
        ('流速大小','m/s',np.hypot(t2.u[-1],t2.v[-1]),green),
        ('悬沙浓度','g/L',t2.t[0,-1],purple),
        ('首层泥沙面密度','kg/m²',ga.m[0,0,-1],cmap('#faf5e1 #f4c564 #d87a36 #913826 #491929'))]):
    panel(ax,name,unit,(interp@data).reshape(H,W),colors,Normalize(0,max(data.max(),1.e-10)))
save(fig,'last_tide.png')

fig,axes=plt.subplots(3,1,figsize=(11,8.4),sharex=True)
fig.subplots_adjust(left=.10,right=.89,top=.815,bottom=.09,hspace=.4)
fig.text(.1,.935,'地形与植被的长期变化',fontsize=20,weight='bold')
fig.text(.1,.892,'床面和淹水按三角形面积加权    ·    植被面积由有植被的元胞数乘以单元面积得到',color='#496c75')
for ax,(label,xx,yy,col,fmt) in zip(axes,[
        ('平均床面变化  /  m',years,dz@weight,'#a6552c','.3f'),
        ('平均淹水时间占比  /  %',years[1:],th[1:]@weight,'#126d99','.1f'),
        ('植被面积  /  km²',ca_years,ca_area,'#077760','.3f')]):
    ax.set_title(label,loc='left',fontsize=11,pad=7)
    ax.plot(xx,yy,lw=2.3,color=col,marker='o' if xx is ca_years else None,ms=4)
    ax.scatter(xx[-1],yy[-1],s=28,color=col,clip_on=False)
    ax.annotate(format(yy[-1],fmt),(xx[-1],yy[-1]),xytext=(9,0),textcoords='offset points',
                color=col,fontsize=11,weight='bold',va='center')
    ax.set_xlim(0,end)
    ax.margins(y=.14)
    ax.grid(axis='y',color='#dce5e9')
    ax.spines[['top','left','right']].set_visible(False)
    ax.tick_params(length=0)
axes[-1].set_xlabel('模拟年')
save(fig,'trends.png')
# Standalone viewer. The slider indexes saved frames, including the CA interval.
series=[]
for n,(title,unit,data,colors,norm,desc) in enumerate(fields):
    frames=[]
    palette=colors(np.linspace(0,1,256),bytes=True)[:,:3].flatten()
    for step in range(1 if n in (2,4) else 0,len(data)):
        year=int(ca_years[step]) if n==5 else step
        pixels=np.asarray(norm(raster(n,step))).clip(0,1)
        im=Image.fromarray(np.rint(pixels*255).astype('uint8'))
        im.putpalette(palette)
        value=(f'植被面积  {ca_area[step]:.3f} km²' if n==5 else
               f'全域均值  {data[step]@weight:.3f} {unit}')
        frames.append([year,value,encode(im)])
    gradient=','.join(mpl.colors.to_hex(colors(v)) for v in np.linspace(0,1,33))
    labels=[f'{val:.3g}' for val in norm.inverse(np.linspace(0,1,5))]
    if n==5:
        gradient='#f2efe0 50%,#04735b 50%'
        labels=['无植被','有植被']
    series.append(dict(title=title,unit=unit,desc=desc,frames=frames,gradient=gradient,labels=labels))
page="""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Demeter · 年度结果</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#edf3f4;color:#143746;font:15px/1.55 "Microsoft YaHei",sans-serif}
main{max-width:1040px;margin:auto;padding:20px}header,.row,nav,#scale,.ticks{display:flex;align-items:center;justify-content:space-between;gap:10px}
h1{font-size:24px;margin:0}nav{justify-content:start;flex-wrap:wrap;margin:14px 0}
button{border:1px solid #b4cbce;color:#194557;border-radius:7px;background:white;padding:8px 13px;font:inherit;cursor:pointer}
button:hover{border-color:#007969}button.active{background:#075c59;color:white;border-color:#075c59}
article{background:white;border-radius:14px;padding:18px 28px;box-shadow:0 3px 16px #1838460b}
#title{font-size:19px;font-weight:bold}#year{color:#007768;font-weight:bold;font-size:21px}#map{display:block;width:100%;aspect-ratio:2;margin-top:12px}
#legend{height:10px;border-radius:2px;margin:12px 0 3px}.ticks,#scale,small{font-size:13px;color:#4a6771}
#desc{color:#47646e;margin:8px 0 15px}input{accent-color:#007768;flex:1;min-width:40px}
#stats{color:#06716d}#extra{width:100%}small{display:block;margin:12px 0}
@media(max-width:600px){main{padding:9px}article{padding:12px}header,.row{flex-wrap:wrap}button{font-size:13px;padding:6px}h1{font-size:19px}}
</style>
<main><header><h1>Demeter　年度结果</h1><span>TELEMAC 9.1.1　/　0 – ENDYEAR 年</span></header>
<nav id="nav"></nav><article><div id="annual">
<div class="row"><span id="title"></span><span id="stats"></span><span id="year"></span></div>
<img id="map" alt="年度空间分布"><div class="ticks"><span>−2000</span><span>−1000</span><span>0</span><span>1000</span><span>2000</span></div>
<div id="legend"></div><div id="scale"></div><div id="desc"></div>
<div class="row"><button id="prev">上一帧</button><input aria-label="选择模拟年" id="slider" type="range" min="0"><button id="next">下一帧</button><button id="play">播放</button></div>
<small>横坐标 X 以米计，纵坐标 Y 从下至上为 −1000 至 1000 m。颜色范围在各年间固定。TH 和 JB 从第 1 年开始，元胞图只显示实际保存的年份。</small>
</div><img id="extra" hidden alt="结果图"></article></main>
<script>
const data=SERIES, more=EXTRA, el=id=>document.getElementById(id);
let active=0, year=ENDYEAR, tick=null;
const slider=el('slider');
function stop(){clearInterval(tick);tick=null;el('play').textContent='播放'}
function draw(i){
 const a=data[active];i=Math.min(a.frames.length-1,Math.max(0,i));slider.value=i;
 const frame=a.frames[i];year=frame[0];el('year').textContent='第 '+year+' 年';
 el('map').src='data:image/png;base64,'+frame[2];el('stats').textContent=frame[1];
}
function show(n){
 stop();active=n;[...el('nav').children].forEach((b,i)=>b.classList.toggle('active',i===n));
 el('annual').hidden=n>=data.length;el('extra').hidden=n<data.length;
 if(n>=data.length){el('extra').src='data:image/png;base64,'+more[n-data.length];return}
 const a=data[n];el('title').textContent=a.title+(a.unit?'  /  '+a.unit:'');
 el('legend').style.background='linear-gradient(to right,'+a.gradient+')';
 el('scale').innerHTML=a.labels.map(v=>'<span>'+v+'</span>').join('');
 el('desc').textContent=a.desc;slider.max=a.frames.length-1;
 draw(a.frames.reduce((j,v,i)=>v[0]<=year?i:j,0));
}
[...data.map(x=>x.title),'长期趋势','末潮终点'].forEach((v,i)=>{
 const b=document.createElement('button');b.textContent=v;b.onclick=()=>show(i);el('nav').append(b)
});
slider.oninput=()=>{stop();draw(+slider.value)};
el('prev').onclick=()=>{stop();draw(+slider.value-1)};
el('next').onclick=()=>{stop();draw(+slider.value+1)};
el('play').onclick=()=>{if(tick){stop();return}
 if(+slider.value===+slider.max)draw(0);el('play').textContent='暂停';
 tick=setInterval(()=>{draw(+slider.value+1);if(+slider.value===+slider.max)stop()},active===5?500:200)};
show(3);
</script></html>"""
extra=[base64.b64encode((DEST/n).read_bytes()).decode('ascii') for n in ['trends.png','last_tide.png']]
page=page.replace('ENDYEAR',str(end)).replace('EXTRA',json.dumps(extra)).replace('SERIES',json.dumps(series,ensure_ascii=False))
(DEST/'index.html').write_text(page,encoding='utf8')
print('Saved figures and interactive viewer to',DEST)

