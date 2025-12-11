"""x向传播计算程序"""
import matplotlib.cm as cm
import taichi as ti
import numpy as np



ti.init(arch = ti.gpu, default_fp = ti.f64)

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

# gemoetry configuration
AB = 1
AE = 2.4
DE = 4
angle = 15
theta=np.deg2rad(angle)
cos_2theta=np.cos(2*theta)
sin_2theta=np.sin(2*theta)
tan_theta=np.tan(theta)

# corner points
x_l = y_b = 0
x_B = AB
x_r = DE
y_t = AE
y_C = (DE - AB) * np.tan(np.deg2rad(angle)) + y_b

# grid resolution
#有限体积法不包含边界网格
nx=NX = 200
ny=NY = 200
resx = nx
resy = ny
nx1 = int(nx * (AB / DE))   #区分左右两个区域的网格点数
nx2 = nx + 1 - nx1
nx = nx1 + nx2 - 1

#size of region
Lx=DE
Ly=AE

# size of grid
dx = Lx/ NX
dy = Ly / NY

d_xi=dx
d_eta=1.0/NY

# time
t=0.0
dt = ti.field(ti.f64, shape=())
cfl = 0.25

cmap_name = 'jet'  # python colormap
img_field = 0      # 0:density, 1: schlieren, 2:vorticity, 3: velocity mag

# coordinate
coord = ti.Vector.field(2, ti.f64, shape=(NX + 6, NY + 6))
coord_xe=ti.Vector.field(2, ti.f64, shape=(NX + 6, NY + 6))

#坐标变换矩阵,用来计算eta_x和eta_y
eta_xy=ti.Vector.field(2, ti.f64, shape=(NX + 6, NY + 6))

# conserved quantitiy
# q 包含四个分量
q = ti.Vector.field(4, ti.f64, shape=(NX + 6, NY + 6))
q_old = ti.Vector.field(4, ti.f64, shape=(NX + 6, NY + 6))
img = ti.field(ti.f64, shape=(resx + 6, resy + 6))

#变换后的q_hat
q_hat=ti.Vector.field(4, ti.f64, shape=(NX + 6, NY + 6))
q_hat_old=ti.Vector.field(4, ti.f64, shape=(NX + 6, NY + 6))

J_m1=ti.field(ti.f64, shape=(NX + 6, NY + 6))  #J_m1 格点变换系数，保存了每个点雅克比行列式的倒数，实际值等于h

# flux
F = ti.Vector.field(4, ti.f64, shape=(NX + 6, NY + 6))
G = ti.Vector.field(4, ti.f64, shape=(NX + 6, NY + 6))
S = ti.Vector.field(4, ti.f64, shape=(NX + 6, NY + 6))
R = ti.Vector.field(4, ti.f64, shape=(NX + 6, NY + 6))



"""定义函数部分"""
@ti.func
def get_h(x_p):
    """计算h值,输入点坐标x_p"""
    h_b2t=0.0
    if x_p<AB:
        h_b2t=AE
    else:
        h_b2t=AE
        h_b2t=AE - (x_p-AB)/(DE-AB) * y_C
    
    return h_b2t

@ti.func
def get_y_bottom(x_p):
    """计算h值,输入点坐标x_p"""
    y_bt=0.0
    if x_p<AB:
        y_bt=y_b
    else:
        #y_bt=AE
        y_bt=y_b+(x_p-AB)/(DE-AB) * y_C
    
    return y_bt

@ti.kernel
def initialize():
    """初始化"""
    """ 初始化坐标网格"""
    for i, j in ti.ndrange((0,NX + 6), (0, NY + 6)):
        x_ij=(i - 2.5) * dx 
        coord[i, j][0] = (i - 2.5) * dx       #x坐标,-2.5的意思是半网格,i=0,1,2都是ghost node
        h_b2t=get_h(x_ij)     #上下沿距离
        y_bt=get_y_bottom(x_ij)   #下沿y坐标
        dy_tmp=h_b2t/NY     #dy
        coord[i, j][1] = (j - 2.5) * dy_tmp+y_bt  #格点y坐标

        #计算xi,eta系下的坐标
        coord_xe[i, j][0]=x_ij    #\xi =x
        #d_eta=1.0/NY
        coord_xe[i, j][1]=(j - 2.5) *d_eta   #y=y

        #计算雅克比变换系数，J^{-1}=h
        J_m1[i, j]=h_b2t

        #计算坐标变换偏导数矩阵eta_xy
        if x_ij<AB:
            eta_xy[i, j][0]=0.0    
            eta_xy[i, j][1]=1/h_b2t
        else:
            eta_xy[i, j][0]= (coord_xe[i, j][1]-1) *tan_theta/h_b2t 
            eta_xy[i, j][1]=1/h_b2t

    # 根据坐标计算q的值。这里设置左层参数L，右层密度R。尽管初始化把边界格点一并初始化了，但反正之后还要用boundary_q_hat处理一次边条件，所以问题不大
    for i, j in ti.ndrange((0,NX + 6), (0, NY + 6)):
        if coord[i, j][0] < AB/4:
            q[i, j][0] = rho0L    #密度
            q[i, j][1] = rho0L*u0L    #速度
            q[i, j][2]=0.0
            #总能的计算确保了能量守恒。能量形式应当注意修改
            q[i, j][3] = (p0L) / (gam - 1.0) + 0.5 * (q[i, j][1] ** 2 + q[i, j][2] ** 2) / q[i, j][0]
        else:
            q[i, j][0] = rho0R    #密度
            q[i, j][1] = q[i, j][0]*u0R
            q[i, j][2]=0.0
            q[i, j][3] = (p0R ) / (gam - 1.0) + 0.5 * (q[i, j][1] ** 2 + q[i, j][2] ** 2) / q[i, j][0]
    
    # 网格变换，计算q_hat
    for i, j in ti.ndrange((0,NX + 6), (0, NY + 6)):  
        for k in ti.static(range(4)):
            q_hat[i,j][k]=q[i,j][k]*J_m1[i,j]


@ti.kernel
def boundary_q_hat():
    """
    边界条件处理。已经可以正确处理q_hat边界了.
    不如假定传进来的就是好的q,q_hat的内点。现在要传出去处理好的q,q_hat边界点
    """
    # 左入口,diriclet条件，定值反射。这里用q处理，推得q_hat.实际上根据守恒律应该转成由q_hat构成的边界条件，这样才能捕捉到入口附近网格变化的影响。这部分已被开发好。
    for i, j in ti.ndrange(3, NY + 6):                 
        q_hat[i, j][0] =2*rho0L*J_m1[i,j]- q_hat[5-i, j][0] 
        q_hat[i, j][1] =2*rho0L*u0L*J_m1[i,j] - q_hat[5-i, j][1] 
        q_hat[i, j][2] = -q_hat[5-i, j][2] 
        q_hat[i, j][3] =2*E0L*J_m1[i,j] -q_hat[5-i, j][3]

        for k in ti.static(range(4)):
            q[i,j][k]=q_hat[i,j][k]/J_m1[i,j]
    #如果我们需要此模块具有不依赖于q_hat且能完全处理q的能力
    # for i, j in ti.ndrange(3, NY + 6):                 
    #     q[i, j][0] =2*rho0L- q[5-i, j][0] 
    #     q[i, j][1] =2*rho0L*u0L - q[5-i, j][1] 
    #     q[i, j][2] = -q[5-i, j][2] 
    #     q[i, j][3] =2*E0L-q[5-i, j][3]

    #     for k in ti.static(range(4)):
    #         q_hat[i,j][k]=q[i,j][k]*J_m1[i,j]

    # 右出口
    for i, j in ti.ndrange((NX + 3, NX + 6), NY + 6):  
        for k in ti.static(range(4)):
            q[i, j][k] = q[2*NX+5-i, j][k]    
            q_hat[i, j][k] = q_hat[2*NX+5-i, j][k]   
           

    # 处理下壁面
    # 对于x方向上的所有网格点（包括边界上的ghost points）
    # 和y方向上前3个网格点（j从0到2，代表上边界外的ghost points）
    # for i, j in ti.ndrange(NX + 6, 3):       
    #     # 应用滑移壁边界条件：速度在壁面上反射，其他变量保持相同
    #     # 这里假设下边界（j=5）为镜像对称面           
    #     q[i, j][0] = q[i, 5 - j][0]  # 密度不变
    #     q[i, j][1] = q[i, 5 - j][1]  # x动量不变(x速度分量不变)
    #     q[i, j][2] = -q[i, 5 - j][2]  # y动量反向(y速度分量反向)
    #     q[i, j][3] = q[i, 5 - j][3]  # 其他变量（如能量）保持相同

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

    # 上出口
    # 对于x方向上的所有网格点（包括边界上的ghost points）
    # 和y方向的后3个网格点（j从NY+3到NY+6，代表下边界外的ghost points）
    for i, j in ti.ndrange(NX + 6, (NY + 3, NY + 6)): 
        for k in ti.static(range(4)):
            q[i, j][k] = q[i, 2 * NY + 5 - j][k]
            q_hat[i, j][k] = q_hat[i, 2 * NY + 5 - j][k]


@ti.kernel
def get_dt():
    # 设置时间步长初始值为1.0e5
    # timestep
    dt[None] = 1.0e5

    # 遍历q中的每个元素
    for i, j in q:
        # 获取q[i, j]的原始变量值
        prim = get_prim(q[i, j])

        # 计算声速a
        a = ti.sqrt(gam * prim[3] / prim[0])

        # 根据cfl条件计算时间步长dtij
        dtij = cfl / ((abs(prim[1]) + a) / dx + (abs(prim[2]) + a) / dy)

        # 使用原子操作更新dt[None]，取dt[None]和dtij中的较小值
        ti.atomic_min(dt[None], dtij)

@ti.func
def get_prim(q):
    """将守恒变量转换为原始变量"""
    # convert conserved variables to primitive variables
    prim = ti.Vector([0.0, 0.0, 0.0, 0.0])
    prim[0] = q[0]  # rho
    prim[1] = q[1] / q[0]  # u
    prim[2] = q[2] / q[0]  # v
    prim[3] = (gam - 1) * (q[3] - 0.5 * (q[1] ** 2 + q[2] ** 2) / q[0])  # p
    return prim

@ti.kernel
def get_q_old():
    for i, j in q:
        q_old[i, j] = q[i, j]
        q_hat_old[i, j] = q_hat[i, j]

@ti.func
def Rho_solver(qL, qR, n):
    """
    求解二维Euler方程的Roe平均格式的Rho通量。目前实质上是Roe平均后的Lax-Friedrichs格式。
    
    Args:
        qL (list): 左侧状态向量，包含密度、x方向速度、y方向速度和总能量。
        qR (list): 右侧状态向量，包含密度、x方向速度、y方向速度和总能量。
        n (list): 法向量，包含x方向和y方向的分量。通常是[1, 0]和[0, 1]。
    
    Returns:
        ti.Vector: Roe平均格式的Rho通量向量。
    
    """
    # normal vector
    nx = n[0]
    ny = n[1]

    # 左侧状态 Left state,从守恒变量得到原始变量
    rL = qL[0]  # rho
    uL = qL[1] / qL[0]  # u
    vL = qL[2] / qL[0]  # v
    pL = (gam - 1.0) * (qL[3] - 0.5 * (qL[1] ** 2 + qL[2] ** 2) / qL[0])  #p
    #沿n方向速度 vnL
    vnL = uL * nx + vL * ny
    #单位质量的焓
    HL = (qL[3] + pL) / rL
    aL = ti.sqrt((gam - 1.0) * (HL - (uL ** 2 + vL ** 2) / 2.0))

    # Right state
    rR = qR[0]  # rho
    uR = qR[1] / qR[0]  # u
    vR = qR[2] / qR[0]  # v
    pR = (gam - 1.0) * (qR[3] - 0.5 * (qR[1] ** 2 + qR[2] ** 2) / qR[0])  #p
    #沿n方向速度 vnR
    vnR = uR * nx + vR * ny
    #单位质量的焓
    HR = (qR[3] + pR) / rR
    aR = ti.sqrt((gam - 1.0) * (HR - (uR ** 2 + vR ** 2) / 2.0))

    # Left and Right fluxes,计算函数f,得到fL和fR。这里考虑到了方向。方向也是原来f和g的区别所在。
    fL = ti.Vector([rL * vnL, rL * vnL * uL + pL * nx, rL * vnL * vL + pL * ny, rL * vnL * HL])
    fR = ti.Vector([rR * vnR, rR * vnR * uR + pR * nx, rR * vnR * vR + pR * ny, rR * vnR * HR])

    # Roe Averages，计算Roe平均值
    rt = ti.sqrt(rR / rL)   #rate,表示\sqrt{\rho_R / \rho_L}
    rho=(rL + rt * rR) / (1.0 + rt)
    u = (uL + rt * uR) / (1.0 + rt)
    v = (vL + rt * vR) / (1.0 + rt)
    H = (HL + rt * HR) / (1.0 + rt)
    a = ti.sqrt((gam - 1.0) * (H - (u ** 2 + v ** 2) / 2.0))
    vn = u * nx + v * ny

    # eigenvalues，特征值，熵修正。这段代码好像没用
    # kappa = 0.1
    # epsilon = kappa * a
    # lamd = ti.Vector([abs(vn - a),abs(vn), abs(vn + a) ]) 
    # for i in ti.static(range(3)):
    #     if lamd[i] < epsilon:
    #         lamd[i] = (lamd[i] ** 2 + epsilon ** 2) / 2.0 / epsilon
    #         #print(lamd[i])

    # # 特征向量
    # vc1=ti.Vector([1.0,u-a*nx,v-a*ny,H-a*vn])
    # vc2=ti.Vector([1.0,u,v,(u**2+v**2)/2])
    # vc3=ti.Vector([0.0,(uR-uL)-(vnR-vnL)*nx,(vR-vL)-(vnR-vnL)*ny,u*(uR-uL)+v*(vR-vL)-vn*(vnR-vnL)])
    # vc4=ti.Vector([1.0,u+a*nx,v+a*ny,H+a*vn])

    # #加上系数
    # dF1=ti.Vector([0.0,0.0,0.0,0.0])
    # dF2=ti.Vector([0.0,0.0,0.0,0.0])
    # dF4=ti.Vector([0.0,0.0,0.0,0.0])

    # for i in ti.static(range(4)):
    #     dF1[i]=lamd[0]*((pR-pL)-rho*a*(vnR-vnL)/(2*a**2))*vc1[i]
    #     dF2[i]=lamd[1]*(((rR-rL)-(pR-pL)/a**2)*vc2[i]+rho*vc3[i])
    #     dF4[i]=lamd[2]*((pR-pL)+rho*a*(vnR-vnL)/(2*a**2))*vc4[i]

    #正统Rho格式计算flux difference，
    #df = ti.Vector([(a + abs(vn)) * (qR[0] - qL[0]),  (a + abs(vn)) * (qR[1] - qL[1]),  (a + abs(vn)) * (qR[2] - qL[2]),  (a + abs(vn)) * (qR[3] - qL[3])])
    #df=ti.Vector([0.0,0.0,0.0,0.0])
    # for i in ti.static(range(4)):
    #     df[i]=dF1[i]+dF2[i]+dF4[i]
    
    # Lax-Friedrichs 通量分裂格式flux difference，通量差df=|A|(q_R - q_L)=2(a + |v_n|)(q_R - q_L),，但是特征值取了Rho平均
    #df = ti.Vector([2 * (a + abs(vn)) * (qR[0] - qL[0]), 2 * (a + abs(vn)) * (qR[1] - qL[1]), 2 * (a + abs(vn)) * (qR[2] - qL[2]), 2 * (a + abs(vn)) * (qR[3] - qL[3])])
    df=ti.Vector([0.0,0.0,0.0,0.0])
    lmds_r=aR+abs(vnR)  #右特征值
    lmds_l=aL+abs(vnL)  #左特征值
    for i in ti.static(range(4)):
        df[i]=2 * (a + abs(vn)) * (qR[i] - qL[i])

    #正统Lax-Friedrichs不需要Rho平均

    # 计算Rho通量Rho flux=0.5*(f_L + f_R - \Delta F) 
    Rho_flux = ti.Vector([0.5 * (fL[0] + fR[0] - df[0]), 0.5 * (fL[1] + fR[1] - df[1]),
                          0.5 * (fL[2] + fR[2] - df[2]), 0.5 * (fL[3] + fR[3] - df[3])])

    return Rho_flux

@ti.func
def Lax_Friedrichs_solver(qL, qR, n):
    # normal vector
    nx = n[0]
    ny = n[1]

    # 左侧状态 Left state,从守恒变量得到原始变量
    rL = qL[0]  # rho
    uL = qL[1] / qL[0]  # u
    vL = qL[2] / qL[0]  # v
    pL = (gam - 1.0) * (qL[3] - 0.5 * (qL[1] ** 2 + qL[2] ** 2) / qL[0])  #p
    #沿n方向速度 vnL
    vnL = uL * nx + vL * ny
    #单位质量的焓
    HL = (qL[3] + pL) / rL
    aL = ti.sqrt((gam - 1.0) * (HL - (uL ** 2 + vL ** 2) / 2.0))

    # Right state
    rR = qR[0]  # rho
    uR = qR[1] / qR[0]  # u
    vR = qR[2] / qR[0]  # v
    pR = (gam - 1.0) * (qR[3] - 0.5 * (qR[1] ** 2 + qR[2] ** 2) / qR[0])  #p
    #沿n方向速度 vnR
    vnR = uR * nx + vR * ny
    #单位质量的焓
    HR = (qR[3] + pR) / rR
    aR = ti.sqrt((gam - 1.0) * (HR - (uR ** 2 + vR ** 2) / 2.0))

    # Left and Right fluxes,计算函数f,得到fL和fR。这里考虑到了方向。方向也是原来f和g的区别所在。
    fL = ti.Vector([rL * vnL, rL * vnL * uL + pL * nx, rL * vnL * vL + pL * ny, rL * vnL * HL])
    fR = ti.Vector([rR * vnR, rR * vnR * uR + pR * nx, rR * vnR * vR + pR * ny, rR * vnR * HR])

    df = ti.Vector([0.0,0.0,0.0,0.0])
    lmds_r=aR+abs(vnR)  #右特征值
    lmds_l=aL+abs(vnL)  #左特征值
    for i in ti.static(range(4)):
        df[i]=2*(lmds_r*qR[i]-lmds_l*qL[i])

    LF_flux = ti.Vector([0.5 * (fL[0] + fR[0] - df[0]), 0.5 * (fL[1] + fR[1] - df[1]),
                          0.5 * (fL[2] + fR[2] - df[2]), 0.5 * (fL[3] + fR[3] - df[3])])
    return LF_flux


@ti.func
def SW_solver(qL, qR, n):
    """Steger-Warming solver,没有开发好，暂时不用"""
    # normal vector
    nx = n[0]
    ny = n[1]

    # 左侧状态 Left state,从守恒变量得到原始变量
    rL = qL[0]  # rho
    uL = qL[1] / qL[0]  # u
    vL = qL[2] / qL[0]  # v
    pL = (gam - 1.0) * (qL[3] - 0.5 * (qL[1] ** 2 + qL[2] ** 2) / qL[0])  #p
    #沿n方向速度 vnL
    vnL = uL * nx + vL * ny
    #单位质量的焓
    HL = (qL[3] + pL) / rL
    aL = ti.sqrt((gam - 1.0) * (HL - (uL ** 2 + vL ** 2) / 2.0))

    # Right state
    rR = qR[0]  # rho
    uR = qR[1] / qR[0]  # u
    vR = qR[2] / qR[0]  # v
    pR = (gam - 1.0) * (qR[3] - 0.5 * (qR[1] ** 2 + qR[2] ** 2) / qR[0])  #p
    #沿n方向速度 vnR
    vnR = uR * nx + vR * ny
    #单位质量的焓
    HR = (qR[3] + pR) / rR
    aR = ti.sqrt((gam - 1.0) * (HR - (uR ** 2 + vR ** 2) / 2.0))

    # Left and Right fluxes,计算函数f,得到fL和fR。这里考虑到了方向。方向也是原来f和g的区别所在。
    fL = ti.Vector([rL * vnL, rL * vnL * uL + pL * nx, rL * vnL * vL + pL * ny, rL * vnL * HL])
    fR = ti.Vector([rR * vnR, rR * vnR * uR + pR * nx, rR * vnR * vR + pR * ny, rR * vnR * HR])

    # eigenvalues，特征值，熵修正。这段代码好像没用
    # kappa = 0.1
    # epsilon = kappa * a
    lamdL = ti.Vector([abs(vnL - aL),abs(vnL), abs(vnL + aL) ]) 
    lamdR = ti.Vector([abs(vnR - aR), abs(vnR), abs(vnR + aR) ])
    # for i in ti.static(range(3)):
    #     if lamd[i] < epsilon:
    #         lamd[i] = (lamd[i] ** 2 + epsilon ** 2) / 2.0 / epsilon
    #         #print(lamd[i])

    df = ti.Vector([0.0,0.0,0.0,0.0])
    f_R=ti.Vector([0.0,0.0,0.0,0.0])
    f_L=ti.Vector([0.0,0.0,0.0,0.0])

    temp= rR/(2*gam)
    w = (3 - gam) / (2 * gam- 2) * (lamdR[1] + lamdR[2]) * aR ** 2  # 特定权重因子
    f_R[0]=temp* (2 * (gam- 1) * lamdR[0] + lamdR[1] + lamdR[2])
    f_R[1]= temp* (2 * (gam - 1) * lamdR[0]  * uR+ lamdR[1] * (uR - aR) + lamdR[2]* (uR+ aR))
    f_R[2] = temp * ((gam - 1) * lamdR[0] * uR** 2 + 0.5 * lamdR[1] * (uR- aR) ** 2 + 0.5 * lamdR[2] * (uR + aR) ** 2 + w)

    temp = rL / (2 * gam)  # 将 rR 改为 rL
    w = (3 - gam) / (2 * gam - 2) * (lamdL[1] + lamdL[2]) * aL ** 2  # 将 lamdR 改为 lamdL, aR 改为 aL
    f_L[0] = temp * (2 * (gam - 1) * lamdL[0] + lamdL[1] + lamdL[2])  # 将 f_R 改为 f_L, lamdR 改为 lamdL
    f_L[1] = temp * (2 * (gam - 1) * lamdL[0] * uL + lamdL[1] * (uL - aL) + lamdL[2] * (uL + aL))  # 将 uR 改为 uL, aR 改为 aL
    f_L[2] = temp * ((gam - 1) * lamdL[0] * uL ** 2 + 0.5 * lamdL[1] * (uL - aL) ** 2 + 0.5 * lamdL[2] * (uL + aL) ** 2 + w)  # 将 uR 改为 uL, aR 改为 aL


    lmds_r=aR+abs(vnR)  #右特征值
    lmds_l=aL+abs(vnL)  #左特征值
    for i in ti.static(range(4)):
        df[i]=2*(lmds_r*qR[i]-lmds_l*qL[i])

    LF_flux = ti.Vector([0.5 * (fL[0] + fR[0] - df[0]), 0.5 * (fL[1] + fR[1] - df[1]),
                          0.5 * (fL[2] + fR[2] - df[2]), 0.5 * (fL[3] + fR[3] - df[3])])
    return LF_flux

@ti.func
def HLL_solver(qL, qR, n):
    """HLL solver"""
    # normal vector
    nx = n[0]
    ny = n[1]

    # 左侧状态 Left state,从守恒变量得到原始变量
    rL = qL[0]  # rho
    uL = qL[1] / qL[0]  # u
    vL = qL[2] / qL[0]  # v
    pL = (gam - 1.0) * (qL[3] - 0.5 * (qL[1] ** 2 + qL[2] ** 2) / qL[0])  #p
    #沿n方向速度 vnL
    vnL = uL * nx + vL * ny
    #单位质量的焓
    HL = (qL[3] + pL) / rL
    aL = ti.sqrt((gam - 1.0) * (HL - (uL ** 2 + vL ** 2) / 2.0))

    # Right state
    rR = qR[0]  # rho
    uR = qR[1] / qR[0]  # u
    vR = qR[2] / qR[0]  # v
    pR = (gam - 1.0) * (qR[3] - 0.5 * (qR[1] ** 2 + qR[2] ** 2) / qR[0])  #p
    #沿n方向速度 vnR
    vnR = uR * nx + vR * ny
    #单位质量的焓
    HR = (qR[3] + pR) / rR
    aR = ti.sqrt((gam - 1.0) * (HR - (uR ** 2 + vR ** 2) / 2.0))

    # Left and Right fluxes,计算函数f,得到fL和fR。这里考虑到了方向。方向也是原来f和g的区别所在。
    fL = ti.Vector([rL * vnL, rL * vnL * uL + pL * nx, rL * vnL * vL + pL * ny, rL * vnL * HL])
    fR = ti.Vector([rR * vnR, rR * vnR * uR + pR * nx, rR * vnR * vR + pR * ny, rR * vnR * HR])


    #maximal and minimal eigenvalues estimate according to Davis (1988)
    # Sl = min(vnL, vnR) - max(aL, aR)
    # Sr = min(vnL, vnR) + max(aL, aR)

    Sl =min(vnL-aL,vnR-aR)
    Sr=max(vnL+aL,vnR+aR)

    # df = ti.Vector([0.0,0.0,0.0,0.0])
    # for i in ti.static(range(4)):
    #     df[i]=dx_tmp/dt[None]*(qR[i]-qL[i])

    #maximal and minimal eigenvalues for one-line form of HLL flux
    Sl = min(Sl, 0.0)
    Sr = max(Sr, 0.0)


    LF_flux = ti.Vector([0.0,0.0,0.0,0.0])
    for i in ti.static(range(4)):
        LF_flux[i]=( Sr * fL[i] - Sl * fR[i] + Sr * Sl * (qR[i] - qL[i]) ) / (Sr - Sl + 1e-14)
    return LF_flux

@ti.func
def HLLC_solver(qL, qR, n):
    """HLLC solver,没有开发好,先别用"""
    # normal vector
    nx = n[0]
    ny = n[1]

    # 左侧状态 Left state,从守恒变量得到原始变量
    rL = qL[0]  # rho
    uL = qL[1] / qL[0]  # u
    vL = qL[2] / qL[0]  # v
    pL = (gam - 1.0) * (qL[3] - 0.5 * (qL[1] ** 2 + qL[2] ** 2) / qL[0])  #p
    #沿n方向速度 vnL
    vnL = uL * nx + vL * ny
    #单位质量的焓
    HL = (qL[3] + pL) / rL
    aL = ti.sqrt((gam - 1.0) * (HL - (uL ** 2 + vL ** 2) / 2.0))

    # Right state
    rR = qR[0]  # rho
    uR = qR[1] / qR[0]  # u
    vR = qR[2] / qR[0]  # v
    pR = (gam - 1.0) * (qR[3] - 0.5 * (qR[1] ** 2 + qR[2] ** 2) / qR[0])  #p
    #沿n方向速度 vnR
    vnR = uR * nx + vR * ny
    #单位质量的焓
    HR = (qR[3] + pR) / rR
    aR = ti.sqrt((gam - 1.0) * (HR - (uR ** 2 + vR ** 2) / 2.0))

    # Left and Right fluxes,计算函数f,得到fL和fR。这里考虑到了方向。方向也是原来f和g的区别所在。
    fL = ti.Vector([rL * vnL, rL * vnL * uL + pL * nx, rL * vnL * vL + pL * ny, rL * vnL * HL])
    fR = ti.Vector([rR * vnR, rR * vnR * uR + pR * nx, rR * vnR * vR + pR * ny, rR * vnR * HR])

    #maximal and minimal eigenvalues estimate according to Davis (1988)
    Sl = min(uL, uR) - max(aL, aR)
    Sr = min(uL, uR) + max(aL, aR)

    #contact wave speed in HLLC approximation
    Sstar = (pR - pL + rR * uL * (Sl - uL) - 
        rR * uR * (Sr - uR)) / (rL * (Sl - uL) - rR * (Sr - uR))
    
    #left starred state
    fSL=ti.Vector([0.0,0.0,0.0,0.0])
    fSL[0]=rL * (Sl - uL) / (Sl - Sstar) 
    fSL[1]=fSL[0] * Sstar 



    # df = ti.Vector([0.0,0.0,0.0,0.0])
    # for i in ti.static(range(4)):
    #     df[i]=dx_tmp/dt[None]*(qR[i]-qL[i])


    LF_flux = ti.Vector([0.0,0.0,0.0,0.0])
    for i in ti.static(range(4)):
        LF_flux[i]=( Sr * fL[i] - Sl * fR[i] + Sr * Sl * (qR[i] - qL[i]) ) / (Sr - Sl + 1e-14)
    return LF_flux


@ti.func
def Lax_solver(qL, qR, n,dx_tmp):
    """Lax solver,有稳定性问题，别用"""
    # normal vector
    nx = n[0]
    ny = n[1]

    # 左侧状态 Left state,从守恒变量得到原始变量
    rL = qL[0]  # rho
    uL = qL[1] / qL[0]  # u
    vL = qL[2] / qL[0]  # v
    pL = (gam - 1.0) * (qL[3] - 0.5 * (qL[1] ** 2 + qL[2] ** 2) / qL[0])  #p
    #沿n方向速度 vnL
    vnL = uL * nx + vL * ny
    #单位质量的焓
    HL = (qL[3] + pL) / rL
    aL = ti.sqrt((gam - 1.0) * (HL - (uL ** 2 + vL ** 2) / 2.0))

    # Right state
    rR = qR[0]  # rho
    uR = qR[1] / qR[0]  # u
    vR = qR[2] / qR[0]  # v
    pR = (gam - 1.0) * (qR[3] - 0.5 * (qR[1] ** 2 + qR[2] ** 2) / qR[0])  #p
    #沿n方向速度 vnR
    vnR = uR * nx + vR * ny
    #单位质量的焓
    HR = (qR[3] + pR) / rR
    aR = ti.sqrt((gam - 1.0) * (HR - (uR ** 2 + vR ** 2) / 2.0))

    # Left and Right fluxes,计算函数f,得到fL和fR。这里考虑到了方向。方向也是原来f和g的区别所在。
    fL = ti.Vector([rL * vnL, rL * vnL * uL + pL * nx, rL * vnL * vL + pL * ny, rL * vnL * HL])
    fR = ti.Vector([rR * vnR, rR * vnR * uR + pR * nx, rR * vnR * vR + pR * ny, rR * vnR * HR])


    df = ti.Vector([0.0,0.0,0.0,0.0])
    for i in ti.static(range(4)):
        df[i]=dx_tmp/dt[None]*(qR[i]-qL[i])


    LF_flux = ti.Vector([0.5 * (fL[0] + fR[0] - df[0]), 0.5 * (fL[1] + fR[1] - df[1]),
                          0.5 * (fL[2] + fR[2] - df[2]), 0.5 * (fL[3] + fR[3] - df[3])])
    return LF_flux


@ti.func
def weno(q1, q2, q3, q4, q5, rl):
    # weno reconstruction
    q = ti.Vector([0.0, 0.0, 0.0, 0.0])
    for m in ti.static(range(4)):
        epsilon = 1.0e-20
        p = 2
        beta0 = 13 / 12 * (q1[m] - 2 * q2[m] + q3[m]) ** 2 + (q1[m] - 4 * q2[m] + 3 * q3[m]) ** 2 / 4
        beta1 = 13 / 12 * (q2[m] - 2 * q3[m] + q4[m]) ** 2 + (q2[m] - q4[m]) ** 2 / 4
        beta2 = 13 / 12 * (q3[m] - 2 * q4[m] + q5[m]) ** 2 + (3 * q3[m] - 4 * q4[m] + q5[m]) ** 2 / 4
        alpha0 = (1 + (abs(beta2 - beta0) / (beta0 + epsilon)) ** p) / 10
        alpha1 = (1 + (abs(beta2 - beta0) / (beta1 + epsilon)) ** p) * 3 / 5
        alpha2 = (1 + (abs(beta2 - beta0) / (beta2 + epsilon)) ** p) * 3 / 10
        w0 = alpha0 / (alpha0 + alpha1 + alpha2)
        w1 = alpha1 / (alpha0 + alpha1 + alpha2)
        w2 = alpha2 / (alpha0 + alpha1 + alpha2)
        if rl == 0: # L
            q[m] = w0 * (q1[m] / 3 - q2[m] * 7 / 6 + 11 * q3[m] / 6) + w1 * (-q2[m] / 6 + 5 * q3[m] / 6 + q4[m] / 3) + w2 * (q3[m] / 3 + 5 * q4[m] / 6 - q5[m] / 6)
        elif rl == 1: # R
            q[m] = w0 * (q1[m] / 3 - q2[m] * 7 / 6 + 11 * q3[m] / 6) + w1 * (-q2[m] / 6 + 5 * q3[m] / 6 + q4[m] / 3) + w2 * (q3[m] / 3 + 5 * q4[m] / 6 - q5[m] / 6)
    return q

@ti.kernel
def flux():
    """计算通量F和G,然后得到推进项R，用于q_hat推进"""
    # 遍历所有网格点，计算\xi方向的通量
    for i, j in ti.ndrange((3, NX + 4), (3, NY + 3)):
        # 初始化qL和qR向量
        qL = ti.Vector([0.0, 0.0, 0.0, 0.0])
        qR = ti.Vector([0.0, 0.0, 0.0, 0.0])
        # 使用WENO算法计算qL和qR,但是是横向i差分.qL构造i-1处，qR构造i处，这样可以用于中间点\hat f[i-1/2,j]=F[i,j]的构建
        qL = weno(q_hat[i - 3, j], q_hat[i - 2, j], q_hat[i - 1, j], q_hat[i, j], q_hat[i + 1, j], 0)
        qR = weno(q_hat[i + 2, j], q_hat[i + 1, j], q_hat[i, j], q_hat[i - 1, j], q_hat[i - 2, j], 1)
        #转回原始q , qL=qL/J_m1[i,j] ,qR=qR/J_m1[i,j]
        for k in ti.static(range(4)):
            qL[k] = qL[k]/J_m1[i,j]
            qR[k] = qR[k]/J_m1[i,j]

        # 调用Rho_solver函数计算通量\hat f[i-1/2,j]=F[i,j],要跟上向量。因为\xi=x，所以协变向量是[1.0, 0.0]
        #F[i, j] = Rho_solver(qL, qR, ti.Vector([1.0, 0.0]))
        F[i, j] = HLL_solver(qL, qR, ti.Vector([1.0, 0.0]))
        #F[i, j] = Lax_Friedrichs_solver(qL, qR, ti.Vector([1.0, 0.0]))
        #F[i, j] = Lax_solver(qL, qR, ti.Vector([1.0, 0.0]),d_xi)
        #变成F_hat，修正的守恒变量，在方程中起到\hat f[i-1/2,j]的作用
        for k in ti.static(range(4)):
            F[i, j][k] = F[i, j][k]*J_m1[i,j]

    # 遍历所有网格点，计算\eta方向的通量
    for i, j in ti.ndrange((3, NX + 3), (3, NY + 4)):
        # 初始化qL和qR向量
        qL = ti.Vector([0.0, 0.0, 0.0, 0.0])
        qR = ti.Vector([0.0, 0.0, 0.0, 0.0])
        # 使用WENO算法计算qL和qR,但是是纵向j差分. 将q替换为q_hat
        qL = weno(q_hat[i, j - 3], q_hat[i, j - 2], q_hat[i, j - 1], q_hat[i, j], q_hat[i, j + 1], 0)
        qR = weno(q_hat[i, j + 2], q_hat[i, j + 1], q_hat[i, j], q_hat[i, j - 1], q_hat[i, j - 2], 1)
        #转回原始q
        # qL=qL/J_m1[i,j]
        # qR=qR/J_m1[i,j]
        for k in ti.static(range(4)):
            qL[k] = qL[k]/J_m1[i,j]
            qR[k] = qR[k]/J_m1[i,j]
        # 调用Rho_solver函数计算通量G,要跟上向量
        #G[i, j] = Rho_solver(qL, qR, eta_xy[i,j])
        G[i, j] = HLL_solver(qL, qR, eta_xy[i,j])
        #G[i, j] = Lax_Friedrichs_solver(qL, qR, eta_xy[i,j])
        #G[i, j] = Lax_solver(qL, qR, eta_xy[i,j],d_eta)
        #变成G_hat
        for k in ti.static(range(4)):
            G[i, j][k] = G[i, j][k]*J_m1[i,j]

    # 遍历所有网格点，计算源项和变化量R
    for i, j in ti.ndrange((3, NX + 3), (3, NY + 3)):
        # 计算源项S
        #S[i, j] = [0, 0, -q[i, j][0], -q[i, j][2]]
        S[i, j] = [0, 0, 0, 0]
        # 计算变化量R[i,j],将用于时间推进q_hat[i,j].采取迎风格式.F[i, j]相当于\hat F[i-1/2,j],G[i, j]相当于\hat G[i,j-1/2]
        #R[i, j] = (F[i, j] - F[i + 1, j]) / dx + (G[i, j] - G[i, j + 1]) / dy + S[i, j] 
        R[i, j] = (F[i, j] - F[i + 1, j]) / d_xi + (G[i, j] - G[i, j + 1]) / d_eta + S[i, j] 

@ti.kernel
def update(rk: ti.i32):
    """rk3更新时间步。已改成q_hat推进"""
    for i, j in ti.ndrange((3, NX + 3), (3, NY + 3)):
        if rk == 0:
            #q[i, j] = q_old[i, j] + dt[None] * R[i, j]
            q_hat[i, j] = q_hat_old[i, j] + dt[None] * R[i, j]
            q[i, j] = q_hat[i, j]/J_m1[i,j]
        if rk == 1:
            #q[i, j] = (q[i, j] + 3 * q_old[i, j] + dt[None] * R[i, j]) / 4
            q_hat[i, j] = (q_hat[i, j] + 3 * q_hat_old[i, j] + dt[None] * R[i, j]) / 4
            q[i, j] = q_hat[i, j]/J_m1[i,j]
        if rk == 2:
            #q[i, j] = (2 * q[i, j] + q_old[i, j] + 2 * dt[None] * R[i, j]) / 3
            q_hat[i, j] = (2 * q_hat[i, j] + q_hat_old[i, j] + 2 * dt[None] * R[i, j]) / 3
            q[i, j] = q_hat[i, j]/J_m1[i,j]

@ti.kernel
def paint(img_field :ti.i32):
    """
    根据输入的img_field,选择输出q[:,:][?],总之就是构造输出矩阵
    输出内容存在img中,img的维度为(resx, resy),还要加上ghost node
    """
    for i, j in img:
        ii = i # min(max(1, i * NX // resx), NX - 2)
        jj = j # min(max(1, j * NY // resy), NY - 2)
        if img_field == 0:    # rho
            img[i, j] = q[ii, jj][0]
        elif img_field == 1:  # numerical schlieren
            img[i,j] = ti.sqrt(((q[ii + 1, jj][0] - q[ii - 1, jj][0]) / dx)**2 +
                             ((q[ii, jj + 1][0] - q[ii, jj - 1][0]) / dy)**2)
        elif img_field == 2:  # vorticity
            img[i, j] = (q[ii + 1, jj][2] - q[ii - 1, jj][2]) / dx - (
                q[ii, jj + 1][1] - q[ii, jj - 1][1]) / dy
        elif img_field == 3:  # q[3]
            img[i, j] = q[ii, jj][3]
        elif img_field == 4:  # pressure
            img[i, j] = (gam - 1.0) * (q[ii, jj][3] - 0.5 * (q[ii, jj][1] ** 2 + q[ii, jj][2] ** 2) / q[ii, jj][0]) 
        elif img_field == 5:  # velocity magnitude ，速度大小
            img[i, j] = ti.sqrt(q[ii, jj][1]**2 + q[ii, jj][2]**2)/q[ii, jj][0]

    # max = -1.0e10
    # min = 1.0e10
    # for i, j in img:
    #    ti.atomic_max(max, img[i, j])
    #    ti.atomic_min(min, img[i, j])
    # max = nL
    # min = nR
    # for i, j in img:
    #     img[i, j] = (img[i, j] - min) / (max - min)
            



"""主程序"""

gui = ti.GUI('Euler Equations', (resx + 6, resy + 6))
cmap = cm.get_cmap(cmap_name)

n = 0
initialize()

#保存初始网格
base_path='./data'    #保存路径
save_path = f"{base_path}/initial.npz" #保存文件名
coord_numpy=coord.to_numpy()
np.savez(save_path, coord_numpy=coord_numpy)

boundary_q_hat()
while gui.running:
    get_dt()
    get_q_old()
    for rk in range(3):
        flux()
        update(rk)
        boundary_q_hat()
    t=t+dt[None]
    if n == 10000:
        exit()
    if n % 20 == 0:
        #输出
        m = int(n/10)
        print(n,t)

        paint(0)    #密度
        gui.set_image(cmap(img.to_numpy()))
        n_numpy=img.to_numpy()  #对于img_field=0,输出的是密度n=rho

        paint(4)    #压力
        p_numpy=img.to_numpy()  #对于img_field=4,输出的是压力p

        paint(5)    #速度
        v2_numpy=img.to_numpy()  #对于img_field=5,输出的是速度v2

        save_path = f"{base_path}/rh_{m}.npz" #保存文件名
        np.savez(save_path, n=n_numpy,p=p_numpy,t=t,v2=v2_numpy)

        # np.savetxt("./data/rh_{:03d}.txt".format(m), out_img)
        
        
        #gui.show("./testfig/rh_new{:03d}.png".format(m))
        gui.show()
    n += 1
