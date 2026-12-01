# 局域任意子与边缘连续谱

[原论文](https://arxiv.org/abs/2602.22322) 的数值模型用两个离散位置态表示局域任意子的隧穿。Discussion 已指出，环外也可能是无能隙边缘，离开的任意子被边缘带走，之后由其他任意子补充。下面给出这一情形的开放系统模型、解析结果和数值比较。以 $\hbar=1$ 书写，频率单位任取。所有参数用于展示不同区间，未用实验寿命做拟合。

## 从环外离散态到连续谱

令 $|L\rangle$ 是环内多一颗 anyon 的状态。把环外态写作 $|E\rangle$，$E$ 为能量，$v(E)$ 为和 $|L\rangle$ 的跃迁幅。定义谱密度 $J(E)=\sum_k |v_k|^2\delta(E-E_k)$。初态在 $L$，演化一个时间 $d$ 后，最低阶跃迁振幅是 $-iv_k\int_0^d e^{i(E_k-E_L)t}dt$。若在每个间隔末理想投影且只计首次逃逸，最低阶速率是

$$
k(d)=d\int J(E)\,\operatorname{sinc}^2[(E-E_L)d/2]\,dE.
$$

这里 $\operatorname{sinc}x=\sin x/x$。窄测量窗、谱在 $E_L$ 平滑时，利用 $\int_{\mathbb R}\operatorname{sinc}^2 x\,dx=\pi$ 得到 $2\pi J(E_L)$。在极短时间且谱权重有限时，$k(d)\sim d\int J(E)dE$。若谱峰偏离 $E_L$，展宽能量窗可能先增加重叠而加快逃逸。此式说明了为什么宽带近常数速率和有限带高测量率端的 $1/I$ 可以出现在同一系统。这里的规则投影核与下节的泊松弱测量核不同。[Kofman–Kurizki 原论文](https://www.nature.com/articles/35014537)

## 用一个可泄漏的共振态计算

以 $|P\rangle$ 表示边缘的一个有效共振，中心取为零。$|L\rangle$ 对它的失谐记作 $\delta$，隧穿频率记作 $g$。$|P\rangle$ 以速率 $\kappa$ 泄到 $|E\rangle$，后者代表环外粒子已离开的配置。$|E\rangle$ 以速率 $r$ 得到补充，恢复 $|L\rangle$。无观测时，这个可泄漏共振给局域态提供 Lorentzian 谱 $J(E)=g^2(\kappa/2)/[\pi(E^2+(\kappa/2)^2)]$。$\kappa$ 是这个谱的全宽。

探针泊松到达，速率 $\gamma=I_{\rm probe}/e^*$。每次到达后对探针两条路径求和，$\rho_{LP}$ 乘 $q=T_1+(1-T_1)e^{2i\theta}$。这与 Mross 的一次散射通道相同。到达过程改成泊松后，平均生成元增加 $\gamma(\mathcal E-1)$，因为 $dt$ 内到一次的概率是 $\gamma dt+O(dt^2)$。该修改引入独立的到达时间涨落，因此其高电流系数应单独计算。生成元为

$$
\mathcal L\rho=-i[H,\rho]+\kappa\mathcal D[|E\rangle\langle P|]\rho
+r\mathcal D[|L\rangle\langle E|]\rho+\gamma(\mathcal E-1)\rho,
$$

其中 $H=\delta |L\rangle\langle L|+g(|L\rangle\langle P|+|P\rangle\langle L|)$，
$\mathcal D[A]\rho=A\rho A^\dagger-\{A^\dagger A,\rho\}/2$。若 $c=\rho_{LP}$、$p_j=\rho_{jj}$，

$$
\dot c=-(\eta+i\delta_{\rm eff})c+ig(p_L-p_P),\qquad
\eta=\kappa/2+\gamma(1-\Re q),\qquad \delta_{\rm eff}=\delta-\gamma\Im q.
$$

同时 $\dot p_L=-2g\Im c+r p_E$、$\dot p_P=2g\Im c-\kappa p_P$。若相干衰减快于占据演化，令 $\dot c\simeq0$，得到 $L\leftrightarrow P$ 有效交换率 $k=2g^2\eta/(\eta^2+\delta_{\rm eff}^2)$。若 $k\ll\kappa$，每次进入 $P$ 大概率被迅速带走，$k_{\rm out}\simeq k$。实部造成能量窗展宽，虚部改变有效失谐。两者都随电流变，所以偏置与失谐的二维扫描比单条寿命曲线信息更充分。

- **宽带近共振。** 当 $|\delta|,\gamma|1-q|\ll\kappa/2$，逃逸率近似 $4g^2/\kappa$。当测量展宽超过有限谱宽，才进入高电流区。
- **偏离窄谱峰。** 若 $\Im q=0$ 且 $\eta<|\delta|$，增加测量率会增加逃逸率，直到 $\eta=|\delta|$。反 Zeno 可以由谱重叠产生。非零 $\Im q$ 增加了随电流移动的有效失谐，谷底的位置和深度随符号而变。
- **高电流。** 在泊松探针模型下，令 $a=1-\Re q$、$b=\Im q$，则 $k_{\rm out}\sim 2g^2a/[(a^2+b^2)\gamma]$。对单次任意子编织 $q=T_1+(1-T_1)e^{2i\theta}$、$q\ne1$，有 $2a/(a^2+b^2)=1/(1-T_1)$。Mross 固定间隔高电流系数则是 $T_1/(1-T_1)$。两者相差的 $1$ 来自泊松间隔的相对方差为 1，这与复现 README 的高电流方差项相符。
- **长寿命边缘态。** 当 $\kappa$ 不再远快于占据交换，$P$ 可以积累并回流。此时应保留三态生成元，自相关可以包含多个衰减模。增加多个边缘峰、左右边缘或有限 antidot 周长产生的等离激元阶梯，也可用同一生成元框架扩展。真实分数霍尔边缘的谱往往受相互作用和温度控制。单 Lorentzian 给出一个可验证实例，实际器件的谱形需要独立测量或用手征 Luttinger 模型计算。[有限周长和边缘相互作用](https://arxiv.org/abs/cond-mat/0701438)

## 有相互作用的边缘谱

手征边缘可以有幂律阈值。以零温的示意谱 $J(E)=A E^{\alpha-1}e^{-E/E_c}\Theta(E)$ 为例，$E_c$ 是高能截止，$\alpha$ 是隧穿算符相关函数的时间衰减指数。只取纯退相干，探针使相干振幅乘 $e^{-\eta |t|}$。对时间积分取实部，弱隧穿率为

$$
k(\delta,\eta)
=2\Re\int_0^\infty dt\,e^{(i\delta-\eta)t}\int_0^\infty dE\,J(E)e^{-iEt}
=2\int_0^\infty dE\,J(E)\frac{\eta}{(E-\delta)^2+\eta^2}.
$$

当 $\delta=0$、$0<\alpha<2$，令 $E=\eta x$。在 $\eta\ll E_c$ 时，剩余积分趋于 $\int_0^\infty x^{\alpha-1}/(1+x^2)\,dx=\pi/[2\sin(\pi\alpha/2)]$，所以 $k\sim A\pi\eta^{\alpha-1}/\sin(\pi\alpha/2)$。在 $\eta\gg E_c$ 则得到 $k\sim 2A E_c^\alpha\Gamma(\alpha)/\eta$。数值积分对 $\alpha=1/3,2/3,1$ 得到前一区间的斜率约 $-0.667,-0.333,0$，后一区间回到 $-1$。见 [阈值谱图](results/edge_threshold.png)。

在理想 $\nu=1/3$ Laughlin 边缘，把局域端近似为冻结的单一电荷矩阵元时，一个边缘准粒子算符可给 $\alpha=1/3$。两个独立边缘各贡献一个准粒子关联因子时，指数相加为 $2/3$。实际 antidot 的等离激元、屏蔽和边缘重构都可能改变有效指数。上述区间要求弱隧穿近似有效，且 $\eta$ 高于热展宽、寿命展宽等低能截止。$\alpha<1$ 时不可把微扰式的发散外推到 $\eta=0$。这些是对候选谱的计算，也说明测到寿命随电流上升本身不能唯一确定离散双态的 $1/I$ 机制。[边缘关联函数与 antidot 等离激元](https://arxiv.org/abs/cond-mat/0701438)
## 数值验证与实验读出

运行 python edge_continuum.py。脚本构造完整的 $9\times9$ Liouville 矩阵，在 601 个测量率上求每种谱的首次逃逸主极点。对本文选的弱隧穿参数，解析式相对误差均小于 0.40%。纯展宽的失谐谱在峰值处比近零测量率快约 3.81 倍，加上所选符号的任意子相位 kick 后快约 6.12 倍。共振宽带在低测量率范围接近平坦。四组有限带模型最终都趋近 $1/\gamma$。

加入补充后，用量子回归计算环内占据的稳态对称化自协方差。设 $N=|L\rangle\langle L|$、$p=\mathrm{Tr}(N\rho_*)$，插入态为 $(N\rho_*+\rho_*N)/2-p\rho_*$。对它作用 $\exp(t\mathcal L)$ 后取 $N$ 的期望。脚本核查了零延迟 $p(1-p)$、平稳态正性及生成元保迹。在三组补充速率下保持同一个首次逃逸极点，稳态占据从 0.18 变到 0.96，自相关随补充加快而明显变短。选定参数下的归一化自相关与两态近似 $\exp[-(r+k_{\rm out})t]$ 相差小于 0.002。左图是首次逃逸，右图是稳态读出。右图使用理想占据对应电导分支的近似，未模拟单次探针分配噪声与锁相滤波。

![连续谱逃逸率和占据自相关](results/edge_continuum.png)

两态极限下，若测到占据比例 $p$ 和自相关时间 $\tau_{\rm corr}$，则 $k_{\rm out}=(1-p)/\tau_{\rm corr}$，$k_{\rm in}=p/\tau_{\rm corr}$。可与独立驻留时间拟合互验。对 [Ronen 图 3](https://arxiv.org/html/2603.11162) 的约 11 秒，只有先核对其时间常数与驻留的定义，再测 $p$ 和两支驻留，才能判断电流依赖主要来自逃逸还是补充。具体的区分是固定 QPC、分别在近共振与两侧失谐扫电流，同时测电子温度及 AB 周期。若高电流寿命饱和，宽带谱和独立非相干通道都可造成平台，需要更宽电流窗或独立调边缘耦合来区分。

**Bunching 可以改变探针通道。** 若单粒子通道的相干乘子为 $q$，且两个同类探针以比内部演化快的间隔相继到达，则一次二连发的乘子为 $q^2$。固定总电荷流时，这样的二连发事件率约减半，因此生成元中的 $\gamma(q-1)$ 变为 $\gamma(q^2-1)/2$。真正相干传播的复合准粒子应使用自身的干涉振幅与绕行相位来构造通道。AB 周期约束有效电荷，入射时间关联还需额外的噪声或时间测量。[GaAs bunching 与解团实验](https://doi.org/10.1038/s41586-025-09143-3)

**GaAs 阱宽进入被测体系一侧。** 在同一拓扑相内，主阱宽度可能通过边缘势、局域波函数重叠和耦合谱改变 $g,\delta,\kappa$。辅助屏蔽层几何也会改变这些量。已有激活能隙系列不能给出这三个参数的宽度依赖。可先比较不同阱宽器件中失谐扫描的谱峰宽度及高电流尾部，再检查是否需要仅改变 $g$ 就能重合。[GaAs 固定密度的阱宽系列](https://doi.org/10.1103/PhysRevLett.127.056801)

