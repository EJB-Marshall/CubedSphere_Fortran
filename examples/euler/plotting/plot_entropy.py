import numpy as np
from matplotlib import pyplot as plt
import h5py


# plt.rcParams.update({"text.usetex": True,
#     "font.family": "serif",
#     "font.serif": "Computer Modern",
#     "savefig.bbox": "tight",
#     "savefig.format": "pdf"})
# plt.rc('font', size=16)


filenames = ['test_N50_K0p2_sigma0p9.hdf5','test_N100_K0p2_sigma0p9.hdf5']#,'test_N200_K0p2_sigma0p9.hdf5']

norms = []

# for k in range(0,np.shape(n_params)[0]):
for k in range(0,np.shape(filenames)[0]):
    file_name = '../HDF_Files/'+filenames[k]
    Output = h5py.File(file_name, 'r')
    t = Output['Time'][:]
    l2norm = Output['L2_Norm'][:]
    h3_x_norm = Output['H3_x_Norm'][:]
    h3_y_norm = Output['H3_y_Norm'][:]
    entropy_norm = Output['entropy_Norm'][:]
    ### Load time data and computational coordinates 
    t = Output['Time'][:]
    x_coords = Output['x_coordinates'][:,:]
    y_coords = Output['y_coordinates'][:,:]
    dx = np.abs(x_coords[1,2]-x_coords[1,1])
    dy = np.abs(y_coords[2,1]-y_coords[1,1])
    N = np.shape(x_coords)[0]
    
    norms.append(entropy_norm)

    plt.plot(t,np.log2(l2norm[:,2]),label=f'$N={N}$')
    # plt.yscale('log')


    print(entropy_norm[1])
# plt.plot(t+5.1,np.exp((-2/3 - 1/n_params[k])*t),'--',color='black',label=r'$ce^{(-\frac{2}{3} -\frac{1}{n})t}$')
# plt.plot(t+5.1,np.exp((-2/3 - 1/n_params[k] + 0.5)*t),'--',color='black',label=r'$ce^{(-\frac{2}{3} -\frac{1}{n} + \frac{1}{2})t}$')
# plt.ylabel(r'$\frac{\mathcal{H}_{3}}{\mathcal{H}_{0}}(t)/\frac{\mathcal{H}_{3}}{\mathcal{H}_{0}}(0)$')
# plt.title(f'$N = $ {N}, $n =$ {n}')
# plt.xlim([0,28])
# plt.yticks([1,1e2,1e4,1e6,1e-2,1e-4,1e-6])#,[r'$0$',r'$\frac{1}{15}$',r'$\frac{2}{15}$',r'$\frac{1}{5}$',r'$\frac{4}{15}$',r'$\frac{1}{3}$'])
# plt.grid(alpha=0.8)
plt.legend()
plt.show()

# plt.plot(t,np.log2(np.abs(norms[1])/np.abs(norms[2])),label=r'$\log_{2}(Q_{50}/Q_{100})$')
# plt.legend()
# plt.show()