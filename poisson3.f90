!Step 3: as Step 2, with a surface charge sigma at the interface (jump condition D_l - D_g = sigma).
!Reads N and sigma from standard input; verified against the exact piecewise-linear solution.
program poisson3
 use thomas_module
 !Declarations
 implicit none
  integer :: N, i, n_gas
  real(8), parameter :: eps_0 = 8.8541878128d-12
  real(8) :: V_left, V_right, L, h, d1, d2, rho_0, eps_1, eps_r1, eps_2, eps_r2, err_max, slope_1, slope_2, sigma
  real(8), allocatable :: x(:), eps(:), eps_h(:), a(:), b(:), c(:), d(:), phi(:), phi_ex(:)
!Parameters
   read *, N, sigma       !number of cells and surface charge read from keyboard
   L = 2.d-3              !distance between the electrodes in metres
   h = L/N                !cell length
   d1 = 1.d-3             !position of the interface
   V_left = 10.d3         !voltage at L-electrode
   V_right = 0.d0         !voltage at R-electrode
   eps_r1 = 1.d0          !relative permittivity of air
   eps_r2 = 80.d0         !relative permittivity of water
   eps_1 = eps_r1*eps_0   !permittivity of air
   eps_2 = eps_r2*eps_0   !permittivity of water
   rho_0 = 0              !charge density
   allocate (x(N), eps(N), eps_h(N-1), a(N), b(N), c(N), d(N), phi(N), phi_ex(N))
!Mesh
    do i=1, N
     x(i) = (i-0.5d0)*h
    end do  
    !we check that interface lies at a cell face 
    !(we have built the mesh in such way that the two half-cells on each side of the interface have the same length h/2,
    !which gives the simple harmonic mean; otherwise a distance-weighted harmonic mean would be needed.)
     n_gas = nint(d1/h)
     if ((abs(n_gas*h - d1)) > 1.d-12*L) then                        !relative tolerance is essential since we have rounding errors
      print *, "Error: interface doesn't lie on a cell face!"
      stop
     end if
!Material properties
 !Permittivity of each cell: cells 1...n_gas are gas, cells n_gas+1...N are liquid
   do i=1, n_gas
    eps(i) = eps_1
   end do
   do i=n_gas+1, N
    eps(i) = eps_2
   end do     
!Assembly  
 !The other material introduces the need for a harmonic mean eps_h
  !Internal faces: eps_h(i) is the permittivity at face i+1/2,
  !i.e. the harmonic mean of eps(i) and eps(i+1)
   do i=1, N-1
    eps_h(i) = (2.d0*eps(i)*eps(i+1))/(eps(i)+eps(i+1))
   end do
  !Internal cells: left face eps_h(i-1), right face eps_h(i)
   do i=2, N-1
    a(i) = -eps_h(i-1)/h
    b(i) = (eps_h(i-1) + eps_h(i))/h
    c(i) = -eps_h(i)/h
    d(i) = rho_0*h
   end do
  !Boundary cells
   a(1) = 0.d0
   b(1) = (2*eps(1) + eps_h(1))/h
   c(1) = -eps_h(1)/h
   d(1) = rho_0*h + (2*V_left*eps(1))/h
   a(N) = -eps_h(N-1)/h
   b(N) = (2*eps(N) + eps_h(N-1))/h
   c(N) = 0.d0
   d(N) = rho_0*h + 2*V_right*eps(N)/h
  !Surface charge: eliminating phi_I from the half-cell fluxes with the jump condition D_l - D_g = sigma,
  !sigma enters the right-hand side of the two interface cells with weights eps_g/(eps_g+eps_l) and eps_l/(eps_g+eps_l)
   d(n_gas) = d(n_gas) + (sigma*eps(n_gas))/(eps(n_gas) + eps(n_gas+1))
   d(n_gas+1) = d(n_gas+1) + (sigma*eps(n_gas+1))/(eps(n_gas) + eps(n_gas+1))
!Thomas
 call thomas(N, a, b, c, d, phi)
  !Exact solution (rho = 0):
    d2 = L - d1
    slope_1 = (-(V_left - V_right)/eps_1 + (sigma*d2)/(eps_1*eps_2)) / (d1/eps_1 + d2/eps_2)
    slope_2 = (-(V_left - V_right)/eps_2 - (sigma*d1)/(eps_1*eps_2))/ (d1/eps_1 + d2/eps_2)
    do i = 1, N
     if (x(i) < d1) then
      phi_ex(i) = V_left + slope_1*x(i)
     else
      phi_ex(i) = V_right + slope_2*(x(i) - L)
     end if
    end do
  !Relative max error:
    err_max = maxval(abs(phi-phi_ex)/(V_left-V_right))
    print *, "err_max =", err_max
  open(unit=7, file="poisson3.txt", status = "replace")
   do i=1, N
    write(7,*)    i, x(i), phi(i), phi_ex(i)
   end do
  close(7)
end program poisson3