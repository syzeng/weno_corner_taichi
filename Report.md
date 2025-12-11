# 压缩折角流动——二维激波楔面反射数值模拟
计算流体力学期末大作业_报告部分
周自恒 物理学院 2000011325
## 问题描述
半无穷大空间均匀来流，流动方向与 EA 垂直。来流与绝热板 ABC 相互作用。流动忽略粘性作用，满足二维欧拉方程。求解之。
![Img](./FILES/Report.md/img-20240606132934.png)
来流状态：

| p(Pa) | T(K)   | u(m/s) | v(m/s) |
| ----- | ------ | ------ | ------ |
| 99719 | 293.15 | 686.47 | 0      |

物性参数选取空气的参数，$R=287.14 \: \text{J/(kg}\cdot \text{K)}$ ,$\gamma=1.4$ .

控制方程：二维欧拉方程，包含连续性方程，x和y向动量方程，能量方程
$$
\frac{\partial U}{\partial t}+\frac{\partial f(U)}{\partial x}+\frac{\partial g(U)}{\partial y}=0\\
$$

$$
\begin{aligned}
U & =[\rho, \rho u, \rho v, E]^{\mathrm{T}}, \\
f(U) & =\left[\rho u, \rho u^{2}+p, \rho v u+p, u(E+p)\right]^{\mathrm{T}}, \\
g(U) & =\left[\rho v, \rho u v+p, \rho v^{2}+p, v(E+p)\right]^{\mathrm{T}}, \\
E & =\rho e+\frac{1}{2} \rho\left(u^{2}+v^{2}\right), \\
e & =c_{v} T \\
p & = \rho R T
\end{aligned}
$$

边界条件：考虑半无穷大空间均匀来流，压缩折角的各个边界条件可以设定如下
![Img](./FILES/Report.md/img-20240606134647.png)
入口边界 AE 为均匀来流，指定固定的参数值和速度值。
绝热板 ABC：假设满足绝热条件和等熵条件，对 T, p, ρ 设定零梯度边界条件，以施加壁面无穿透效果。垂直壁面无速度穿透，平行壁面无粘。
出口边界 CD 和 ED：一种做法是设定零梯度边界条件，以防止激波反射

## 贴体网格和变换关系
对于压缩折角的贴体网格生成，可以按照以下步骤进行：
1. 设置区域的边长和角度;
2. 计算区域顶点的坐标，包括点 B 和点 C 的坐标;
3. 确定网格的分辨率，即网格点的数量;
4. 使用线性插值生成底部和顶部边界的 x 和 y 坐标;
5. 使用循环生成整个二维网格的 x 和 y 坐标，网格点的坐标根据底部和顶部边界进行线性插值。

在坐标变换后，原来的方程组也应当变换为新坐标系下的方程组。

![Img](./FILES/Report.md/img-20240606141822.png)
> 从物理平面到计算平面映射示意图。这样的映射是存在的，但是在 $x=x_B$处不光滑。

蔡庆东《计算流体动力学》讲义2.10.3节给出了方程组在曲线坐标系下的形式。根据讲义推导，坐标变换后，原来守恒形式的方程仍然可以表示为守恒形式。推导过程大意如下：

![Img](./FILES/Report.md/img-20240615205512.png)



针对空间偏导数，我们的变换公式为：
![Img](./FILES/Report.md/img-20240617135644.png)

这样，我们就可以计算每一点变换的雅克比行列式J,进而完成 $q$ 到 $\hat{q}$ 的变量替换。

## 变换后的控制方程
$$
\partial_{t} \hat{U}+\partial_{\xi} \hat{F}+\partial_{\eta} \hat{G}=0
$$




$$
\begin{aligned}
\hat U & =J^{-1} [\rho, \rho u, \rho v, E]^{\mathrm{T}}, \\
\hat F & =J^{-1} \left[\rho U, \rho u U+\xi_x p, \rho v U+\xi_y p, U(E+p)\right]^{\mathrm{T}}, \\
\hat G & =\left[\rho V, \rho u V+\eta_x p, \rho v V+\eta_y p, V(E+p)\right]^{\mathrm{T}}, \\
E & =\rho c_{v} T +\frac{1}{2} \rho\left(u^{2}+v^{2}\right), p  = \rho R T
\end{aligned}
$$
求解域：
$$
\begin{align}
\xi &\in (0,4),x_B  = 1 \\
\eta &\in (0,1)
\end{align}
$$

时间直接向前推进守恒型变量 $\hat U$ ，我们需要由其导出其它物理量。首先我们会计算$U=J \hat U$ .然后，记U的四个分量为$U_1, U_2, U_3, U_4$，即
$$
U  =[\rho, \rho u, \rho v, E]^{\mathrm{T}}=[U_1, U_2, U_3, U_4]^{\mathrm{T}}
$$
那么，
$$
u=U_2/U_1, v=U_3/U_1, p=(\gamma -1)(U_4-0.5(U_2^2+U_3^2)/U_1),T=p/U_1 R \\
\rho u^2=U_2^2/U_1, \rho v^2=U_3^2/U_1, \rho uv=U_2U_3/U_1, u(E+p)=\frac{U_2}{U_1}(U_4+p),v(E+p)=\frac{U_3}{U_1}(U_4+p)    
$$
从而根据这些信息计算通量 $\hat F,\hat G$ 的差分。

## 边界条件和虚拟网格
在有限体积框架下，我们在边界外设置虚拟网格（ghost points），以避免边界条件计算时出现边界问题。虚拟网格和内点的关系应当正确反映边界条件。
### 入口条件
入口 ( $\xi =0，\eta \in (0,1)$ )，按照“来流状态”赋值，是Dirichlet边条件。由状态方程知，$p,\rho,T$只有两个为独立变量，在给定的入口参数下，来流状态完全确定，等价于$U$的四个分量均取固定值。在设置虚拟格点时，可以考虑入口两侧对称位置的平均值为入口值，示例代码如下
```python
    # 左入口
    for i, j in ti.ndrange(3, NY + 6):                 
        q_hat[i, j][0] =2*rho0L*J_m1[i,j]- q_hat[5-i, j][0] 
        q_hat[i, j][1] =2*rho0L*u0L*J_m1[i,j] - q_hat[5-i, j][1] 
        q_hat[i, j][2] = -q_hat[5-i, j][2] 
        q_hat[i, j][3] =2*E0L*J_m1[i,j] -q_hat[5-i, j][3]
```
### 绝热壁面条件
无粘欧拉流体的绝热壁面条件，要求垂直壁面动量为零（反射，Dirichlet）,剩余物理量（密度，总能量，平行壁面动量）垂直壁面的梯度为零（无反射，Neumann）。
在斜面上，我们可以推导虚拟格点动量 $(p_x',p_y')$ 和临近内点物理量 $(p_x,p_y)$ 的关系。
<img src="./FILES/Report.md/img-20240615213341.png" alt="Img" style="zoom: 67%;" />

有了反射关系后，处理虚拟格点就比较容易了。以下是示例代码：
```python
    # 下绝热壁
    for i, j in ti.ndrange(NX + 6, 3):       
        # 应用滑移壁边界条件：速度在壁面上反射，其他变量保持相同
        if coord[i,j][0]>AB:
            q_hat[i, j][0] = q_hat[i, 5 - j][0]  # 密度不变
            # 切向动量不变，法向动量反向
            q_hat[i, j][1] = q_hat[i, 5 - j][1]*cos_2theta + q_hat[i, 5 - j][2]*sin_2theta   
            q_hat[i, j][2] = q_hat[i, 5 - j][1]*sin_2theta - q_hat[i, 5 - j][2]*cos_2theta
            q_hat[i, j][3] = q_hat[i, 5 - j][3]  # 其他变量（如能量）保持相同
        else:
            q_hat[i, j][0] = q_hat[i, 5 - j][0]  # 密度不变
            # 切向动量不变，法向动量反向
            q_hat[i, j][1] = q_hat[i, 5 - j][1]
            q_hat[i, j][2] = - q_hat[i, 5 - j][2]
            q_hat[i, j][3] = q_hat[i, 5 - j][3]  # 其他变量（如能量）保持相同
```


### 出口条件
出口条件采用无反射条件，都是Neumann边条件。示例代码：
```python
    # 上出口
    # 对于x方向上的所有网格点（包括边界上的ghost points）
    # 和y方向的后3个网格点（j从NY+3到NY+6，代表下边界外的ghost points）
    for i, j in ti.ndrange(NX + 6, (NY + 3, NY + 6)): 
        for k in ti.static(range(4)):
            q[i, j][k] = q[i, 2 * NY + 5 - j][k]
            q_hat[i, j][k] = q_hat[i, 2 * NY + 5 - j][k]

    # 右出口
    for i, j in ti.ndrange((NX + 3, NX + 6), NY + 6):  
        for k in ti.static(range(4)):
            q[i, j][k] = q[2*NX+5-i, j][k]    
            q_hat[i, j][k] = q_hat[2*NX+5-i, j][k]   
```

## 求解器
### 有限体积法和时间推进
非线性矢量方程，如欧拉方程$U_t +F_x=0$ ,其积分形式的表达式为：
$$
\frac{\partial}{\partial t} \int_{l} U \mathrm{~d} x+\int_{l} \frac{\partial F}{\partial x} \mathrm{~d} x=0
$$
将其作用于每个控制体，可以得到半离散的常微分方程
$$
\frac{\mathrm{d}}{\mathrm{d} t} U_{i}=-\frac{1}{\Delta x_{i}}\left[F(U)_{i+\frac{1}{2}}-F(U)_{i-\frac{1}{2}}\right]\equiv R_{i}(U)
$$
扩展至二维情形，考虑坐标变换后的守恒方程
$$
\partial_{t} \hat{q}+\partial_{\xi} \hat{F}+\partial_{\eta} \hat{G}=0
$$
同样有
$$
\frac{\mathrm{d}}{\mathrm{d} t} q_{i}=-\frac{1}{\Delta \xi_{i}}\left[F_{i+\frac{1}{2}}-F_{i-\frac{1}{2}}\right] -\frac{1}{\Delta \eta_{j}}\left[G_{j+\frac{1}{2}}-G_{j-\frac{1}{2}}\right] \equiv R_{i,j}
$$
构造出 $R_{i,j}$ 后，我们就可以选择时间推进方法，例如3阶龙格库塔（RK3）.现在问题归结于如何得到 $R_{i,j}$，也就是如何得到界面数值通量 $F_{i-\frac{1}{2}},G_{j-\frac{1}{2}}$等。



### 迎风型差分格式

对于迎风型格式，数值通量
$$
\hat{F}_{j+1 / 2}=\frac{1}{2}\left(F_{j}+F_{j+1}\right)-\frac{1}{2}|A|\left(U_{j+1}-U_{j}\right) 
$$

更一般地，我们不一定要使用 j , j+1 处的原始物理量，也可以选择重构后的。因此，将上式写成左右流动矢量$U_L,U_R$ 以及它们对应的 $F_L,F_R$​ 形式：
$$
\hat F_{i + \frac{1}{2},j} = \frac{1}{2}\left( F_R + F_L \right) - \frac{1}{2}\Delta F=\frac{1}{2}\left( F_R + F_L -|A|(U_R - U_L) \right) 
$$
其中$|A|$是通量Jacobi 矩阵 A 的“绝对值”，按照如下方式定义： 先将A对角化，$A=L\Lambda L^{-1}$，然后对对角阵每个元素取绝对值 $|\Lambda|=\text{diag}\{|\lambda_1|,|\lambda_2|,\dots,|\lambda_n|\}$，由此构造出$|A|=L|\Lambda|L^{-1}$。

使用迎风型差分格式计算的步骤是：首先构造$U_R , U_L$,本项目通过WENO重构完成；然后处理数值通量，核心是处理 $|A|(U_R - U_L)$ , 本项目测试使用了Lax-Friedrichs 通量分裂和HLL格式。

### WENO重构
在程序中，WENO重构的思想是对多个位置的守恒量 $U$ 作加权平均，得到“间断面”左右两侧的流动量矢量。对于二维情形，我们还要同时构造上下侧的通量。

一个好的WENO构造器只需要五个模板点求可以构造$U_L$和$U_R$。在实际程序中,我们将$U$记为`q`,用`q[,][k]`代表U的第k个分量,用`q1,q2,q3,q4,q5`代表五个模板点$q_{i-3},q_{i-2},q_{i-1},q_i,q_{i+1},$ 或$q_{i-2},q_{i-1},q_i,q_{i+1}$。它们当然是矢量。
```python
def weno(q1, q2, q3, q4, q5, rl):
    # weno reconstruction.rl == 0: left, rl == 1: right
    #return : q_L or q_R

# 使用WENO算法计算qL和qR
qL = weno(q[i - 3, j], q[i - 2, j], q[i - 1, j], q[i, j], q[i + 1, j], 0)
qR = weno(q[i + 2, j], q[i + 1, j], q[i, j], q[i - 1, j], q[i - 2, j], 1)
# qL和qR随后用于计算数值通量
```


### Lax-Friedrichs 通量分裂
Lax-Friedrichs 通量分裂是一种比较简单的处理数值通量的方法。通量的 Jacobi 矩阵 A 最大特征值的绝对值是 $\lambda^*=|v_n|+c$ , $c$ 是声速。据此，可将Jacobi矩阵分解：

![Img](./FILES/Report.md/img-20240617140610.png)

![Img](./FILES/Report.md/img-20240617140643.png)


> 参考课程讲义：蔡庆东，《计算流体动力学》，7.11节，p267


```python
def Lax_Friedrichs_solver(qL, qR, n):
    # ... #计算各物理量,fL,fR
    #计算 \Delta F
    df = ti.Vector([0.0,0.0,0.0,0.0])
    lmds_r=aR+abs(vnR)  #右特征值
    lmds_l=aL+abs(vnL)  #左特征值
    for i in ti.static(range(4)):
        df[i]=2*(lmds_r*qR[i]-lmds_l*qL[i])

    #计算界面通量
    LF_flux = ti.Vector([0.5 * (fL[0] + fR[0] - df[0]), 0.5 * (fL[1] + fR[1] - df[1]),
                          0.5 * (fL[2] + fR[2] - df[2]), 0.5 * (fL[3] + fR[3] - df[3])])
    return LF_flux
```

### HLL格式
Harten, Lax 和 van Leer  给出了一种近似计算 Godunov 通量的方法，即 HLL Riemann解。这种方法的基本想法是假设解是由两个波分开的三个常数状态，波速可以给出，然后可以通过积分形式的守恒律方程给出界面通量的近似表达式。

在使用HLL近似解时，首先需要给出波速的计算方法。在 HLL 中，需要给出左右界面波速 $S_L$ 和 $S_R$.讲义提到，一种最简单的取法是：

![Img](./FILES/Report.md/img-20240617142206.png)

由此计算通量表达式：
$$
F_{i+1/2}=\frac{S_{R} F_{L}-S_{L} F_{R}+S_{L} S_{R}\left(U_{R}-U_{L}\right)}{S_{R}-S_{L}}
$$

```python
def HLL_solver(qL, qR, n):
    # ... #计算各物理量,fL,fR
    #计算波速
    Sl =min(vnL-aL,vnR-aR)
    Sr=max(vnL+aL,vnR+aR)

    Sl = min(Sl, 0.0)
    Sr = max(Sr, 0.0)

    # 计算通量
    LF_flux = ti.Vector([0.0,0.0,0.0,0.0])
    for i in ti.static(range(4)):
        LF_flux[i]=( Sr * fL[i] - Sl * fR[i] + Sr * Sl * (qR[i] - qL[i]) ) / (Sr - Sl + 1e-14)
    return LF_flux

```
### 初始条件
初始时设置激波间断在角点B之前，全场同流速。初始时实际是构成了一个黎曼问题，类似Sod激波管。若设置压缩折角 $\theta=0$ ，问题彻底回退为Sod 激波管问题，只不过这里用二维求解器求解，问题关于y坐标对称。

```python
"""设置参数"""
#初始参量
T0L=293.15
T0R=293.15

p0L=99719.0
p0R=1000.0

R_const=287.14

rho0L=p0L/(R_const*T0L)
rho0R=p0R/(R_const*T0R)

u0L=686.47
u0R=686.47

gam = 1.4  # ratio of specific heats

E0L=p0L/(gam-1)+0.5*rho0L*(u0L**2)
```


![Img](./FILES/Report.md/img-20240617143112.png)



## 压缩折角计算结果
### Lax-Friedrichs 
首先采用Lax-Friedrichs 通量分裂。取$\theta=15\degree$ ，能清楚看到激波在折角反射结果。最终流场收敛至稳态，激波角45度。以下绘制密度$\rho$图

初始间断刚到角点：

![Img](./FILES/Report.md/img-20240617105653.png)

间断继续向前推进：

![Img](./FILES/Report.md/img-20240617144855.png)

最终收敛到稳态：

![Img](./FILES/Report.md/img-20240617105600.png)

### HLL
HLL格式下结果和Lax-Friedrichs 结果总体相似。这里展示收敛至稳态的结果
密度：
![Img](./FILES/Report.md/img-20240617163833.png)
压强：
![Img](./FILES/Report.md/img-20240617163809.png)
速度大小：
![Img](./FILES/Report.md/img-20240617163647.png)




## 数值验证：Sod 激波管问题
取压缩折角 $\theta=0$ 时，问题回退为Sod 激波管问题。
### Lax-Friedrichs


![Img](./FILES/Report.md/img-20240617112930.png)

### HLL

![Img](./FILES/Report.md/img-20240617144533.png)


## 附录A 其它求解器尝试

### Roe近似Riemann求解器
基于Godunov定理，Roe提出了一个近似Riemann解算器，称为Roe Riemann求解器。在本项目中，采用通量差分分裂Roe格式，在x方向上计算界面通量的精确值:
$$
\hat F_{i + \frac{1}{2},j} = \frac{1}{2}\left( F_{i + \frac{1}{2},j}^R + F_{i + \frac{1}{2},j}^L \right) - \frac{1}{2}\Delta F=\frac{1}{2}\left( F_{i + \frac{1}{2},j}^R + F_{i + \frac{1}{2},j}^L -|A|(q_R - q_L) \right) 
$$
耗散项$\Delta F$的计算是Roe近似的核心，这个问题通常会归为处理 $|A|$.按照蔡庆东cfd讲义7.11.3节的思想，耗散项可以分为三部分$F_1,F_{2,3,4},F_{5}$计算：
![Img](./FILES/Report.md/img-20240616143525.png)
在三维情形下，三个分量的表示方式是
![Img](./FILES/Report.md/img-20240616143606.png)
其中$(n_x,n_y,n_z)$是坐标方向，$V$是协变速度。所有带$\sim$的符号都是Rho平均的结果，$\Delta(\cdot)=(\cdot)_R-(\cdot)_L$.Rho平均表达式是：
$$
\begin{align}
\tilde \rho  & = \frac{{{\rho _R}\sqrt {{\rho _R}}  + {\rho _L}\sqrt {{\rho _L}} }}{{\sqrt {{\rho _R}}  + \sqrt {{\rho _L}} }}\\
\tilde u  & = \frac{{{u_R}\sqrt {{\rho _R}}  + {u_L}\sqrt {{\rho _L}} }}{{\sqrt {{\rho _R}}  + \sqrt {{\rho _L}} }}\\
\tilde v  & = \frac{{{v_R}\sqrt {{\rho _R}}  + {v_L}\sqrt {{\rho _L}} }}{{\sqrt {{\rho _R}}  + \sqrt {{\rho _L}} }}\\
\tilde h  & = \frac{{{h_R}\sqrt {{\rho _R}}  + {h_L}\sqrt {{\rho _L}} }}{{\sqrt {{\rho _R}}  + \sqrt {{\rho _L}} }}\\
\tilde a  & = \sqrt {\left( {\gamma  - 1} \right)\left[ {\tilde h - \frac{1}{2}\left( {{{\tilde u}^2} + {{\tilde v}^2}} \right)} \right]} \\
\tilde v_n &=\tilde u n_x+\tilde v n_y
\end{align}
$$
.实际使用以上公式计算 $F_1,F_{2,3,4},F_{5}$ 时可能遇到不收敛的问题。一种权衡之计是把$\Delta F$改的尽可能简单。这里可以采用类似 Lax-Friedrichs 的方法，把左右最大特征值改成Rho平均的结果：

$$
\Delta F=2(a + |v_n|)(q_R - q_L)
$$

在程序中，这部分代码体现为函数 Rho_solver 。可以正常求解，但解和 Lax-Friedrichs 差不多。

### Lax格式
![Img](./FILES/Report.md/img-20240617232803.png)

Lax格式在时间推进时并不是在原来点上更新，若要适配这一点就要更改程序的时间推进，这破坏了原程序主体框架。而如果只是对通量项修改，封装成函数 Lax_solver，在实际求解中，这么做会有稳定性问题。

### 其它
HLLC_solver,开发了一半。
SW_solver,即Steger Warming 通量分裂格式，在拓展至二维、任意方向时遇到了理论问题。
