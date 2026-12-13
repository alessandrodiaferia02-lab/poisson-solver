program poisson1
 implicit none
  integer :: N, i
  real(8), parameter :: eps_0 = 8.8541878128d-12
  real(8) :: V_left, V_right, L, h, rho_0, eps, err_max
  real(8), allocatable :: x(:), a(:), b(:), c(:), d(:), phi(:), phi_ex(:)  
 !Parameters
   read *, N        !number of cells read from keypad
   L = 2.d-3        !distance between the electrodes in metres
   h = L/N          !cell lenght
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
  !Fosse stata rho non uniforme sarebbe bastato allocare rho come un vettore con un valore per cella
 do i = 1, N
    !print *, i, a(i), b(i), c(i), d(i)
 end do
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
   contains 
    subroutine thomas(N, a, b, c, d, phi)
     implicit none
      integer, intent(in) :: N
      real(8), intent(in) :: a(N), b(N), c(N), d(N)
      real(8), intent(out) :: phi(N)
      integer :: i
      real(8) :: cp(N), dp(N), m
      !Forward
       cp(1) = c(1)/b(1)
       dp(1) = d(1)/b(1)
       do i=2, N
        m = b(i) - a(i)*cp(i-1)             !coeff che moltiplica x(i) dopo aver sostituito la riga precedente
        cp(i) = c(i)/m                      !coeff che moltiplica la sopra-diag dopo sostituzione e divisione
        dp(i) = (d(i) - a(i)*dp(i-1))/m     !coeff che moltiplica il termine noto dopo sostituzione e divisione
       end do
        phi(N) = dp(N)
      !Backward
       do i=N-1, 1, -1
        phi(i) = dp(i) - cp(i)*phi(i+1)
       end do
    end subroutine thomas
   
    


end program






