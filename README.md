# CFD6-二维欧拉方程求解器与压缩折角流动算例
by 周自恒 物理学院 2000011325

此项目的目的是构造二维欧拉方程求解器，具体案例为压缩折角流动。项目基于有限体积框架，对所求问题生成贴体网格，欧拉方程转换为曲线坐标系下的守恒形式，求解器采用WENO重构法。目前，在数值通量选用Lax-Friedrichs或HLL格式情况下，程序可以正确的计算出压缩折角流动中的激波反射。

### 报告内容
[Report.md](Report.md) 或 [Report.pdf](Report.pdf) 这是全面的技术报告。
FILES 文件夹，保存了 [REPORT.md](documents/REPORT.md) 所用图片、用于拼图的ppt、作业题目等，可以不看。
data 文件夹和opfig 文件夹分别是数据的保存位置和可视化图形输出位置，运行主程序和绘图程序后，内容绘保存在里面。

### 核心程序文件
weno_corner_main.py 这是主要的计算程序。
load_weno_data.py     这是数据处理程序。
py_imageio_combine2gif.py 这是图片转gif脚本。

### 程序环境依赖
程序的运行依赖以下核心环境：
1. Python 3.8
2. Numpy
3. taichi
4. Matplotlib
5. imageio

主程序weno_corner_main.py 使用taichi进行数值计算，因此需要安装taichi。taichi是一款用于GPU加速计算的库，目前支持 python 3.7/3.8/3.9/3.10 (64-bit)，可以参考[taichi官网](https://www.taichi-lang.org/)。

解决好python版本问题后，可以使用pip进行安装：
```
pip install taichi
```
运行主程序时，主程序最前面的代码可以选择使用cpu还是gpu。建议有独显就用gpu。
```python
ti.init(arch = ti.gpu, default_fp = ti.f64)
```
作者环境信息：
```
[Taichi] version 1.7.1, llvm 15.0.1, commit 0f143b2f, win, python 3.8.17
[Taichi] Starting on arch=cuda
```



### 计算主程序
核心程序文件为 weno_corner_main.py.文件最前面是参数设置部分，中间是函数定义，最后是主程序，调用函数。

```python
#...导入库
#...设置参数
#...定义函数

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
#循环体，计算时间推进。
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
        #...输出
    n += 1
```
核心函数和过程：
1. initialize() 初始化网格，生成坐标和速度。
2. get_dt(),根据设定的CFL数计算时间推进步长dt。
3. boundary_q_hat()，处理边界条件，体现为根据内点值给边界点赋值。
4. flux()，计算通量，背后调用weno函数进行重构，然后选择通量求解器（可用Lax_Friedrichs_solver 或 HLL_solver，其余solver先别用，见报告说明）
5. update(rk),按照三阶龙格库塔法推进时间。
6. 结果保存和输出。通过 paint 函数，将需要保存的物理量输出到img数组，转成numpy格式后保存为npz文件。设定每隔20个时间步输出一次。结果保存在data文件夹中。

程序使用了taichi的gui功能。若不希望显示gui或在linux服务器下不支持gui，可将gui相关代码注释后使用，记得循环条件稍作更改。

### 数据读取与可视化
load_weno_data.py 负责了数据的读取和可视化。

首先介绍一下数据存储的格式。数据主要保存为静态数据initial.npz和动态数据rh_{n}.npz.静态数据保存了初始条件和网格，动态数据保存了n\*10步之后的结果。在主程序中，可以选择要输出的内容，然后在load_weno_data.py 作相应修改。load_weno_data.py 现在可以绘制密度、压强、速度大小的二维彩图，另有被注释的代码可以y轴中线处密度沿x方向的分布图。若要选取绘什么图，可以注释不用的整段绘图代码。

### 绘制动图
py_imageio_combine2gif.py 可以自动拼接图片为动图。
![Alt text](n_pcolor.gif)