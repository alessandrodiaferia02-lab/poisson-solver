!Step 1: 1D Poisson equation, single material, uniform volume charge.
!Cell-centred finite volumes; verified against the exact parabola (second-order convergence).
program poisson1
 use thomas_module
 implicit none
  integer :: N, i
  real(8), parameter :: eps_0 = 8.8541878128d-12
  real(8) :: V_left, V_right, L, h, rho_0, eps, err_max
  real(8), allocatable :: x(:), a(:), b(:), c(:), d(:), phi(:), phi_ex(:)  
 !Parameters
   read *, N        !number of cells read from keyboard
   L = 2.d-3        !distance between the electrodes in metres
   h = L/N          !cell length
   V_left = 10.d3   !voltage at L-electrode
   V_right = 0.d0   !voltage at R-electrode
   eps = eps_0      !permittivity of air
   rho_0 = 0.05d0     !charge density
   allocate (x(N), a(N), b(N), c(N), d(N), phi(N), phi_ex(N))
 !Mesh
   do i=1, N
    x(i) = (i-0.5d0)*h
   end do  
   !print *, x(:)
 !Assembly
   do i=2, N-1
    a(i) = -eps/h
    b(i) = 2*eps/h
    c(i) = -eps/h
    d(i) = rho_0*h
   end do
  !First cell
   a(1) = 0.d0
   b(1) = 3*eps/h
   c(1) = -eps/h
   d(1) = rho_0*h + 2*V_left*eps/h
  !Last cell
   a(N) = -eps/h
   b(N) = 3*eps/h
   c(N) = 0.d0
   d(N) = rho_0*h + 2*V_right*eps/h
  !If rho had been non-uniform, it would have sufficed to allocate rho as a vector with one value per cell.
 !Thomas
  call thomas(N, a, b, c, d, phi)
   do i=1, N
     phi_ex(i) = V_left + (V_right - V_left)*x(i)/L + (rho_0*x(i)*(L-x(i)))/(2*eps)
    end do
  err_max = maxval(abs(phi-phi_ex)/(V_left-V_right))
  !print *, phi_ex(:)
  !print *, phi(:)
  open(unit=7, file = "poisson1.txt", status = "replace")
  do i=1, N
   write(7,*)     i, x(i), phi(i), phi_ex(i)
  end do
  close(7)
  open(unit=8, file= "convergence.txt", position= "append")                   !adds text at the end of the file
  write(8,*)      N, h, err_max
  close(8) 
  print *, "N =", N, "  err_max =", err_max
end program






