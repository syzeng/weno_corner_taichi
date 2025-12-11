import numpy as np
import matplotlib.cm as cm
import matplotlib.pyplot as plt
import os
cmap = cm.get_cmap('jet')


base_path='./data'    #保存路径

##########读取初始网格############
# 根据基础路径和格式化后的输出次数构建完整的文件名
filename = f"{base_path}/initial.npz"
# 加载.npz文件
with np.load(filename, allow_pickle=True) as data:
    # 提取数组数据
    coord_numpy = data['coord_numpy']

x=coord_numpy[:,:,0]
y=coord_numpy[:,:,1]
nx,ny=x.shape

save_folder = './opfig/'
for out_iter in range(900,901, 2):
    #"""    从.npz文件加载模拟数据。    """
    # 将输出次数格式化为四位数字符串，不足四位时前面补零
    #formatted_iter = f"{out_iter:03d}"

    # 根据基础路径和格式化后的输出次数构建完整的文件名
    filename = f"{base_path}/rh_{out_iter}.npz"

    # 加载.npz文件
    with np.load(filename, allow_pickle=True) as data:
        # 提取数组数据
        n = data['n']
        t = data['t']
        p = data['p']
        v2= data['v2']

    fig, ax = plt.subplots()
    pcm = plt.pcolormesh(x, y, n, cmap=cmap, shading='auto')
    # 添加颜色条，不需要指定boundaries
    cbar = fig.colorbar(pcm, ax=ax, orientation='vertical')
    cbar.set_label('rho')
    # 设置坐标轴的比例相同，使得图形保持矩形
    ax.set_aspect('equal')
    ax.set_xlabel('X')  
    ax.set_ylabel('Y') 
    ax.set_title('t={:.8f}s'.format(t))
    folder1=os.path.join(save_folder,f'npcolor/')
    if not os.path.exists(folder1):
        os.makedirs(folder1)
    save_path = os.path.join(folder1, f"rh_{out_iter}.png")
    plt.savefig(save_path) 
    #plt.show()
    plt.close()

    #绘制压强
    fig, ax = plt.subplots()
    pcm = plt.pcolormesh(x, y, p, cmap=cmap, shading='auto')
    # 添加颜色条，不需要指定boundaries
    cbar = fig.colorbar(pcm, ax=ax, orientation='vertical')
    cbar.set_label('p')
    # 设置坐标轴的比例相同，使得图形保持矩形
    ax.set_aspect('equal')
    ax.set_xlabel('X')  
    ax.set_ylabel('Y') 
    ax.set_title('t={:.8f}s'.format(t))
    folder1=os.path.join(save_folder,f'p_color/')
    if not os.path.exists(folder1):
        os.makedirs(folder1)
    save_path = os.path.join(folder1, f"p_{out_iter}.png")
    plt.savefig(save_path) 
    #plt.show()
    plt.close()


    #绘制速度
    fig, ax = plt.subplots()
    pcm = plt.pcolormesh(x, y, v2, cmap=cmap, shading='auto')
    # 添加颜色条，不需要指定boundaries
    cbar = fig.colorbar(pcm, ax=ax, orientation='vertical')
    cbar.set_label('|v|')
    # 设置坐标轴的比例相同，使得图形保持矩形
    ax.set_aspect('equal')
    ax.set_xlabel('X')  
    ax.set_ylabel('Y') 
    ax.set_title('t={:.8f}s'.format(t))
    folder1=os.path.join(save_folder,f'v_color/')
    if not os.path.exists(folder1):
        os.makedirs(folder1)
    save_path = os.path.join(folder1, f"v_{out_iter}.png")
    plt.savefig(save_path) 
    #plt.show()
    plt.close()

    # # 绘制 n 随x变化
    # y_slice_index=int(ny/2)
    # plt.figure(figsize=(10, 6))
    # plt.plot(x[:,y_slice_index], n[:,y_slice_index])
    # plt.xlabel('x')
    # plt.ylabel('rho')  # 这里假设y轴是某种值，您可以根据实际情况修改
    # plt.title('t={:.8f}s'.format(t))
    # #plt.show()
    # folder2=os.path.join(save_folder,f'n_x/')
    # if not os.path.exists(folder2):
    #     os.makedirs(folder2)
    # save_path = os.path.join(folder2, f"n_x_{out_iter}.png")
    # plt.savefig(save_path)
    # plt.close()

        # # 创建一个新的图像窗口
        # plt.figure(figsize=(10, 6))
        
        # # 使用 imshow 绘制 n 的彩色图像，其中 cmap 为之前获取的颜色映射表
        # img_plot = plt.imshow(n.T, cmap=cmap, interpolation='nearest')
        
        # # 添加颜色条
        # plt.colorbar(img_plot, label='Color Scale')
        
        # # 设置标题和坐标轴标签
        # plt.title(f'n distribution at iteration {out_iter}')
        # plt.xlabel('X-axis')
        # plt.ylabel('Y-axis')
        
        # # 显示图像
        # plt.show()
