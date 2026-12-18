For Telemac integration (optional):
Install Telemac (supported versions: v8p2r0, v8p2r1, 9.1.1)
Install pputils

1. 蟹类影响植被高度；
该路径下文件“user_t2d/dragfo.f”line 50-51
原表达
!     STEM HEIGHT
      K = 5.9D-1
现在修改成如下
K0 = 5.9D-1
DK = 0.10D
K = K0 - DK

2. 蟹类影响植被定植、扩张、死亡；
确定蟹类响应函数
原表达
        p_est = (P * fct.step_tanh(th, TH50[0], TH95[0])
                   * fct.step_tanh(jb, JB50[0], JB95[0]))
        p_die = Q * (1 - (1 - fct.step_tanh(th, TH50[1], TH95[1]))
                       * (1 - fct.step_tanh(jb, JB50[1], JB95[1])))
        r_exp = (R * fct.step_tanh(th, TH50[2], TH95[2])
                   * fct.step_tanh(jb, JB50[2], JB95[2]))
修改成
fct.step_tanh(TD, TD50[0], TD95[0])
fct.step_tanh(TD, TD50[1], TD95[1])
fct.step_tanh(TD, TD50[2], TD95[2])
待修改项：
td,矩阵TD50[]和TD95[]
td表示蟹类活动的时间比例，目前和水位胁迫对齐，使用th代替td

4. 蟹类影响底泥启动；
（待定）
