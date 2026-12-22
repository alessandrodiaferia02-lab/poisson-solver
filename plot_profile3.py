import numpy as np
import matplotlib.pyplot as plt

#Plot step 3
#Data
#parameters must match poisson3.f90
data0 = np.loadtxt("poisson3_sigma_0.txt")
data1= np.loadtxt("poisson3_sigma_-1.d-4.txt")
data2 = np.loadtxt("poisson3_sigma_1.d-4.txt")
x = data0[:,1]
phi_0 = data0[:,2]
phi_1 = data1[:,2]
phi_2 = data2[:,2]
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
x_ex = np.array([0, d1, L])
sigma_1 = -1e-4
sigma_2 = 1e-4
phi_ex_1 = np.array([0,sigma_1*d1*d2/(eps_1*eps_2) / (d1/eps_1 + d2/eps_2), 0])
phi_ex_2 = np.array([0,sigma_2*d1*d2/(eps_1*eps_2) / (d1/eps_1 + d2/eps_2), 0])
x = x*1e3    
x_ex = x_ex*1e3                     
phi_0 = phi_0*1e-3                                
phi_1 = phi_1*1e-3                                
phi_ex_1 = phi_ex_1*1e-3 
phi_2 = phi_2*1e-3                                
phi_ex_2 = phi_ex_2*1e-3 
#Electric field on the liquid faces
x_f = np.zeros(len(x) - 1)                                            #face positions
for i in range(len(x) - 1):
 x_f[i] = (x[i+1] + x[i])/2 
E_0 = -np.diff(phi_0)/np.diff(x)    #sigma = 0
E_1 = -np.diff(phi_1)/np.diff(x)    #sigma = -1e-4
E_2 = -np.diff(phi_2)/np.diff(x)    #sigma = +1e-4
liq = x_f > d1*1e3 + 1e-6           #faces inside the liquid

#Exact field in the liquid
phi_I0 = (V_left*d2/eps_2 + V_right*d1/eps_1)/(d1/eps_1 + d2/eps_2)*1e-3   #interface potential for sigma = 0 [kV]
E_ex0 = (phi_I0 - V_right*1e-3)/(d2*1e3)
E_ex1 = (phi_I0 + phi_ex_1[1] - V_right*1e-3)/(d2*1e3)   #phi_ex_1[1] = shift of phi_I due to sigma
E_ex2 = (phi_I0 + phi_ex_2[1] - V_right*1e-3)/(d2*1e3)
#Plot
fig, (ax1,ax2) = plt.subplots(1,2, figsize = (11,4))
ax1.plot(x, phi_1 - phi_0, "o", color="r", label="σ=-1e-4 C/m²")
ax1.plot(x_ex, phi_ex_1, "--", color="r")
ax1.plot(x, phi_2 - phi_0, "o", color="b", label="σ=+1e-4 C/m²")
ax1.plot(x_ex, phi_ex_2, "--", color="b")
ax1.set_xlabel("x [mm]")
ax1.set_ylabel("φ(σ) − φ(σ=0) [kV]")
ax1.set_title("Effect of surface charge density on the profile")
ax1.legend()
ax2.plot(x_f[liq], E_0[liq], "o", color="k", label="σ = 0")
ax2.plot(x_f[liq], E_1[liq], "o", color="r", label="σ = -1e-4 C/m²")
ax2.plot(x_f[liq], E_2[liq], "o", color="b", label="σ = +1e-4 C/m²")
ax2.axhline(E_ex0, ls="--", color="k")
ax2.axhline(E_ex1, ls="--", color="r")
ax2.axhline(E_ex2, ls="--", color="b")
ax2.axhline(0, color="gray", lw=0.5)
ax2.set_xlabel("x [mm]")
ax2.set_ylabel("E [kV/mm]")
ax2.set_title("Electric field in the liquid")
ax2.legend()
fig.tight_layout()
fig.savefig("profile3.png", dpi=150)