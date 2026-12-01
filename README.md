# Anyon Zeno effect

David F. Mross 的 [arXiv:2602.22322v1](https://arxiv.org/abs/2602.22322v1) 图 3–4 数值复现。作者的 23 个作图文件来自 [Zenodo 18996949](https://doi.org/10.5281/zenodo.18996949)，许可为 CC BY 4.0。原始文件和 MD5 清单保存在 author/。图 1–2 对应下面的两能级与散射推导。图 3–4 的数据均来自模拟。

    node reproduce.mjs
    node compare.mjs
    node validate_trajectories.mjs
    python -m pip install numpy matplotlib
    python verify_kraus.py
    python plot.py

实验对应关系、早期编织证据与 GaAs 阱宽假说见 [实验对照](EXPERIMENTS.md)。环外边缘连续谱、补充动力学及泊松探针见 [开放系统扩展](EDGE_CONTINUUM.md)。

需要 Node.js 20+ 和 Python 3。图 3(d) 默认每个磁通跑 8 条轨迹，每条 6400 万次散射，合计 10.24 亿次。图 3(c) 每个相位跑 100 万次。图 4 全扫描用精确平均通道，并抽样运行独立条件轨迹。结果、图像和逐点数据在 results/。随机数种子固定。

## 1. 两能级体系与绕行

取基底 $(|1\rangle,|0\rangle)$ 表示 Bob 在干涉回路内、外。$X,Y,Z$ 是该基底上的 Pauli 矩阵，

$$
N=(1+Z)/2,\qquad H=\hbar(\Omega X+\Omega_\Delta Z),
\qquad \gamma_M=I/e^*.
$$

$\hbar\Omega$ 是隧穿矩阵元，两态对角能量差为 $2\hbar\Omega_\Delta$。令 $d$ 为散射间隔，均值 $\bar d=1/\gamma_M$。由 $(\Omega X+\Omega_\Delta Z)^2=F^2\,1$，其中 $F=\sqrt{\Omega^2+\Omega_\Delta^2}$，得

$$
U(d)=\cos(Fd)\,1-i\sin(Fd)(\Omega X+\Omega_\Delta Z)/F.
$$

QPC1 上，Alice 反射振幅含 $Q=\exp(2i\theta N)$。令 $\sigma_+=|1\rangle\langle0|$，$\sigma_-=\sigma_+^\dagger$，则 $\sigma_+Q^{-1}\sigma_-Q=e^{2i\theta}N$，对应 Bob 在 Alice 两次反向跨边缘之间完成一圈绕行。记 $t_j=\sqrt{T_j},r_j=\sqrt{R_j}$，$R_j=1-T_j$。在选定的端口相位下，QPC1 输出 $t_1|D_1\rangle|B\rangle+r_1|D_2\rangle Q|B\rangle$，即原文式 (3)–(4)。

## 2. 读出与条件状态

QPC2 在 Alice 的两条路径上作用

$$
S_2=\begin{pmatrix} t_2&r_2 e^{-i\alpha}\\ -r_2 e^{i\alpha}&t_2\end{pmatrix},
\quad \alpha=2\theta+\phi.
$$

与 QPC1 输出相乘，并吸收第二端口整体相位，得到作用在 Bob 上的 Kraus 算符

$$
K_1=t_1t_2\,1+r_1r_2e^{-i\alpha}Q,\qquad
K_2=-t_1r_2\,1+r_1t_2e^{-i\alpha}Q.
$$

交叉项相消，且 $Q^\dagger Q=1$，所以 $\sum K_j^\dagger K_j=\sum K_jK_j^\dagger=1$。在态 $|B'\rangle=U(d)|B\rangle$ 中令 $p_{\rm in}=\langle B'|N|B'\rangle$，则

$$
p(D_1)=T_1T_2+R_1R_2+2t_1t_2r_1r_2
[p_{\rm in}\cos\phi+(1-p_{\rm in})\cos(\phi+2\theta)].
$$

这对应原文式 (6)，其中原文公式的相位坐标为 $-\phi$。另一端口概率为 $1-p(D_1)$。独立轨迹按 $p(D_j)=\|K_j|B'\rangle\|^2$ 抽样，然后更新 $|B\rangle\leftarrow K_j|B'\rangle/\sqrt{p(D_j)}$。图 3 用 $D_2$ 对应导电支路，并用 $\phi$ 对齐作者直方图。对 FPI，冻结 Bob 占据 $n$ 后，逐圈的额外复振幅为 $r_1r_2 e^{i\chi_n}$，其中 $\chi_1=\phi,\chi_0=\phi+2\theta$，整体反射符号吸收入相位。求和所有重复圈得到 $A_n=t_1t_2/(1-r_1r_2e^{i\chi_n})$，故 $|A_n|^2=T_1T_2/(1+R_1R_2-2r_1r_2\cos\chi_n)$。弱反射展开的首个干涉项为 $2T_1T_2 r_1r_2\cos\chi_n$。此阶的 $T_1T_2$ 和 $t_1t_2$ 都可取 1，复现式 (6) 的弱反射极限。冻结近似要求 Alice 的多路径传播时间短于 Bob 的演化时间。数值复现的散射模型是 OMZI。

当 $T_1=T_2=1/2,\theta=\pi/2,\phi=0$，有 $K_1=N,K_2=-(1-N)$，端口整体负号可吸收，即式 (7)。每次投影间的跃迁概率是 $p=(\Omega/F)^2\sin^2(Fd)$，占据差的单步特征值是 $1-2p$。无 detuning 时为 $\cos(2\Omega d)$。

## 3. 平均通道与自相关

对两个 drain 的结果求和，消去 $S_2$，

$$
\mathcal M(\rho)=\mathbb E_d[T_1 U\rho U^\dagger+R_1 Q U\rho U^\dagger Q^\dagger].
$$

QPC2 和磁通改变条件轨迹与读出对比度，平均通道只依赖 QPC1。即使 QPC2 全开时 drain 概率与占据无关，QPC1 的输出仍可纠缠。对散射前的态，求和后非对角元乘 $T_1+R_1 e^{2i\theta}$。当两路径均有权重、绕行相位非平凡且 Bob 起初具有相干时，模长下降，纯度下降。

写 $\rho=(1+{\bf r}\cdot\boldsymbol{\sigma})/2$。定义 $q=T_1+R_1e^{-2i\theta}$，相位符号来自用 $r_x+i r_y$ 表示横向 Bloch 分量。令 $\hat u=(\Omega,0,\Omega_\Delta)/F$ 及 $J_{\hat u}{\bf r}=\hat u\times{\bf r}$，则

$$
M=D\overline{\mathcal R},\quad
D=\begin{pmatrix}\Re q&-\Im q&0\\\Im q&\Re q&0\\0&0&1\end{pmatrix},
\quad
\overline{\mathcal R}=\hat u\hat u^T+c(1-\hat u\hat u^T)+sJ_{\hat u}.
$$

Rodrigues 公式给出 $c+is=\mathbb E[e^{2iFd}]$。若 $d=\bar d(1+\xi)$，$\xi$ 在 $[-w,w]$ 上均匀分布，积分得

$$
c+is=e^{2iF/\gamma_M}\operatorname{sinc}(2Fw/\gamma_M),
\qquad \operatorname{sinc}(x)=\sin x/x.
$$

通道保持平稳态 $\rho_*=1/2$ 单位矩阵。初态按等概率抽取内、外纯态，故轨迹集合从平稳密度矩阵出发。若三个 Bloch 特征值的模均小于 1，平稳态唯一。

设 $E=K_2^\dagger K_2=a1+bZ$，$a=(p_{2,\rm in}+p_{2,\rm out})/2$，$b=(p_{2,\rm in}-p_{2,\rm out})/2$。$X_n$ 表示第 $n$ 个粒子到达 $D_2$。对 $k\ge1$，第一次读出后未归一化的状态是 $K_2\rho_*K_2^\dagger=E/2$，随后通过 $k-1$ 步通道和最后一步的测量，因此

$$
\mathbb E[X_nX_{n+k}]
=a^2+b^2 e_z^T\overline{\mathcal R}M^{k-1}e_z
=a^2+b^2(M^k)_{zz}.
$$

末式使用 $e_z^TD=e_z^T$。零延迟的二值方差是 $a(1-a)$。若高斯权重为 $h_j$，平滑后自协方差为 $\sum_{ij} h_i h_j C_X(k+i-j)$。平滑影响短时间散粒噪声，远离滤波窗时保留指数斜率。轨迹代码按 20 个事件预平均，在抽稀网格上用标准差 100 个事件、截断于 $4\sigma$ 的高斯。精确曲线的零延迟采用长时通道项的延拓。

对称双态跳转生成元的占据差特征值为 $-2\Gamma$，故原文式 (1) 对应 $C(\Delta t)\propto e^{-2\Delta t/\tau_{\rm anyon}}$。若正实极点 $\lambda$ 支配占据衰减，便有

$$
\Gamma=-\tfrac{\gamma_M}{2}\log\lambda,\qquad
\tau_{\rm anyon}=\Gamma^{-1},\qquad \tau_{\rm corr}=\tau_{\rm anyon}/2 .
$$

带抖动时，事件索引乘平均间隔作为时间坐标。代码求 $M$ 的最大实根并用全矩阵幂计算自相关。复模态可能占主导，尤其是编织相位接近零、QPC1 接近全透射或固定间隔发生共振时。单指数只在占据实极点可分辨、可读出时有意义。

## 4. Zeno 和 anti-Zeno 极限

高电流取固定 $q\ne1$，记 $\epsilon=\Omega/\gamma_M$，$\sigma^2=w^2/3$，$v=(0,1)^T$。将 $M$ 分为横向和 $z$ 两块。展开得 $M_{\perp z}=-2\epsilon D_\perp v+O(\gamma_M^{-2})$，$M_{z\perp}=2\epsilon v^T+O(\gamma_M^{-2})$，$M_{zz}=1-2\epsilon^2(1+\sigma^2)+O(\gamma_M^{-4})$，以及 $M_{\perp\perp}\to D_\perp$。消去横向特征向量，

$$
\lambda=M_{zz}+M_{z\perp}(\lambda 1-M_{\perp\perp})^{-1}M_{\perp z}
=1-2\epsilon^2\left[\Re\frac{1+q}{1-q}+\sigma^2\right]+O(\gamma_M^{-3}).
$$

由 $1-q=R_1(1-e^{-2i\theta})$，得 $\Re[(1+q)/(1-q)]=(1-|q|^2)/|1-q|^2=T_1/R_1$。所以

$$
\Gamma_{\rm Z}\simeq\frac{\Omega^2}{\gamma_M}
\left[\frac{T_1}{R_1}+\frac{w^2}{3}\right].
$$

零抖动给出式 (5) 上支。也可由 kick 间隔的几何分布方差 $T_1/(R_1^2\gamma_M^2)$ 和 kick 频率 $R_1\gamma_M$ 得到该比例。间隔抖动以独立方差加上 $w^2/(3R_1\gamma_M^2)$。编织角从高电流主项消失，近全反射时噪声项限制寿命。这个展开要求占据极点与横向子块充分分离。

低电流且固定 $w>0$ 时，$c,s\to0$。此时 $M\to(D\hat u)\hat u^T$，唯一非零极点为

$$
\lambda_{\rm A}=\hat u^T D\hat u
=1-R_1(1-\cos 2\theta)\frac{\Omega^2}{\Omega^2+\Omega_\Delta^2}.
$$

在 $|\Omega_\Delta|\gg\Omega$ 时，展开对数得

$$
\Gamma_{\rm A}\simeq R_1\sin^2\theta\,
\frac{\Omega^2}{\Omega_\Delta^2}\gamma_M .
$$

这给出式 (5) 下支的比例和均匀相位平均下的系数。若先令 $w=0$，再减小电流，则转角扫过一系列共振。中间电流的横向演化含 $q e^{2i\Omega_\Delta/\gamma_M}$，它接近 1 时消去横向分量的分母变小。反射强时 $|q|$ 大且转角显著，图 4(c) 出现深谷和振荡。绘图用完整矩阵计算。

## 5. 作者数据对照

- 图 3 使用 $\theta=\pi/3,\Omega_\Delta=0,T_1=T_2=1/2,\Omega/\gamma_M=2\pi/1000$。由作者直方图确定磁通为 $7\pi/6,7\pi/4$，图上 $G/(e^2/h)=p(D_2)/3$。两组理论 $C$ 振幅相差约 14.9 倍。作者原始自相关在同一窗口 $0.1\tau\le\Delta t\le\tau$ 的平均拟合寿命是 25.309、25.283 个周期，精确通道是 25.331 个周期。独立轨迹拟合分别得到 24.769 和 25.519 个周期，重复间标准误分别为 0.421 和 0.486 个周期。212 个可分辨峰位的中位误差为 0.002 个 drain 概率单位，原始 bin 宽为 0.01。
- 图 4(a) 两个散射间隔系列共 58 点。500 与 1000 系列中位绝对相对误差为 0.21% 和 0.31%。
- 图 4(b) 作者无噪声文件的首列与另外两份文件相差一个等比网格间隔。假定首列整体乘 $2^{1/5}$，中位相对误差从 18.55% 降至 1.49%。原始坐标也绘出。10% 和 50% 噪声按均匀分布半宽解释，中位误差为 0.94% 和 4.04%。
- 图 4(c) 原图标记 $I/[e^*\Omega/(2\pi)]$，按该标注应有 $x=2\pi\gamma_M/\Omega$。在原文 $\Omega_\Delta=50\Omega$ 下，从数据推断的换算为 $x=2\gamma_M/\Omega$，散射间隔均匀半宽 $w=0.5$。按原图标注，五条曲线中位相对误差为 110%–212%。按推断换算，对 562 点逐点比较，五条曲线中位误差为 0.72%–1.61%，并找到同一组五个离散谷底横坐标。CSV 和图中保留两种换算，作者数据横坐标保持原值。该重建与数据相容，作者实现及噪声生成代码未经核实。
- results/validation.json 保存图 3 逐种子拟合及通道极限检查。author_comparison.json 保存逐系列误差。fig4c_compare_*.csv 保存两种换算的逐点模型结果。trajectory_checks.json 保存其它参数下独立轨迹与通道寿命的比较。

图 4 的八个抽样点各跑五条独立轨迹，拟合寿命与通道计算的最大相对差为 3.48%。用 96 点 Gauss–Legendre 积分直接平均 2×2 Kraus 通道，再用 NumPy 特征分解检查图 4(c) 的 562 点，寿命最大相对差为 6.24×10⁻⁹。主导极点全部为正实数，纵向投影残数最小为 0.9987。详见 results/kraus_check.json。

轨迹统计、谱计算和作者文件验证对应论文给出的数值模型及其可观测量。实验上的 $G(t)$ 及器件参数需要实际测量。





