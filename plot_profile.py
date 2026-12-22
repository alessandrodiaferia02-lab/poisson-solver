import numpy as np
import matplotlib.pyplot as plt

#Plot step 1
#Data
data = np.loadtxt("poisson1.txt")   # imports data from file
x = data[:, 1]                      # column 1 (different from Fortran, counting starts at 0)
phi = data[:, 2]
phi_ex = data[:, 3]
V_left = 10e3 #V
V_right = 0
err = np.abs(phi - phi_ex) / (V_left - V_right)
x = x*1e3                                       # convertes in mm for plot visibility
phi = phi*1e-3                                 # " " " "
phi_ex = phi_ex*1e-3                           # " " " "
#Plot
fig, (ax1, ax2) = plt.subplots(1,2, figsize = (11,4))             # creates two panels
ax1.plot(x, phi, "o", label="FV (N=10)")                          # creates first plot in panel 1
ax1.plot(x, phi_ex, "-", label ="exact")                          # creates second plot in panel 1
ax1.legend()              
ax2.plot(x, err)                                                  # creates plot in panel 2
ax2.set_ylim(1e-3, 1e-2)
ax2.set_yscale("log")                                             # convertes y of panel 2 into logarthmic scale
ax1.set_xlabel("x [mm]")   
ax1.set_ylabel("φ [kV]")
ax2.set_xlabel("x [mm]")
ax2.set_ylabel("Relative Error")
ax1.set_title("FV vs analytical solution")
ax2.set_title("Relative error")
fig.tight_layout()                                                 #adapts layout
fig.savefig("profile.png", dpi=150)
