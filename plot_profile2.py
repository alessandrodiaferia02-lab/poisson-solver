import numpy as np
import matplotlib.pyplot as plt

#Plot step 2
#Data
#parameters must match poisson2.f90
data = np.loadtxt("poisson2.txt")
x = data[:,1]
phi = data[:,2]
V_left = 10e3 #V
V_right = 0
L = 2e-3
d1 = 1e-3
d2 = L - d1
eps_0 = 8.8541878128e-12
eps_r1 = 1    
eps_r2 = 80
eps_1 = eps_r1*eps_0    
eps_2 = eps_r2*eps_0
slope_1 = -(V_left - V_right)/eps_1 / (d1/eps_1 + d2/eps_2)
slope_2 = -(V_left - V_right)/eps_2 / (d1/eps_1 + d2/eps_2)
x_f = np.zeros(len(x) - 1)                                            #face positions
x_ex1 = np.array([0, d1, L])
phi_I = (V_left*d2/eps_2 + V_right*d1/eps_1) / (d1/eps_1 + d2/eps_2)
phi_ex = np.array([V_left,phi_I, V_right])
x = x*1e3
x_ex1 = x_ex1*1e3                         
phi = phi*1e-3                                
phi_ex = phi_ex*1e-3 
E = - np.diff(phi)/np.diff(x)
#E has N-1 values so in order to plot we need to use on the x-axis the coordinates of the cell faces not centres                                       
for i in range(len(x) - 1):
 x_f[i] = (x[i+1] + x[i])/2 
slope_1 = slope_1*1e-6
slope_2 = slope_2*1e-6
E_g = - slope_1
E_l = - slope_2
d1 =  d1*1e3
x_ex2 = [0, d1, d1, L*1e3]
E_ex = [E_g, E_g, E_l, E_l]
#Plot
fig, (ax1,ax2) = plt.subplots(1,2, figsize = (11,4)) #creates one row and two columns of panels(ax1 and ax2) with the desired dimension
ax1.plot(x, phi, "o", label= "FV (N=10)")
ax1.plot(x_ex1, phi_ex, "--", label = "exact")
ax1.set_xlabel("x [mm]")
ax1.set_ylabel("φ [kV]")
ax1.set_title("FV vs analytical solution (2 materials)")
ax1.legend()
ax2.plot(x_f, E, "o", label = "FV(N=10)")
ax2.plot(x_ex2, E_ex, "--", label = "exact")
ax2.set_xlabel("x [mm]")
ax2.set_ylabel("E [kV/mm]")
ax2.set_yscale("log")   
ax2.set_title("E vs x")
ax2.legend()
fig.tight_layout()   
fig.savefig("profile2.png", dpi=150)
