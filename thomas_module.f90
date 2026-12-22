!Thomas algorithm for tridiagonal systems:
!a = sub-diagonal, b = diagonal, c = super-diagonal, d = right-hand side, phi = solution.
module thomas_module
 implicit none
  contains
   subroutine thomas(N, a, b, c, d, phi)
      integer, intent(in) :: N
      real(8), intent(in) :: a(N), b(N), c(N), d(N)
      real(8), intent(out) :: phi(N)
      integer :: i
      real(8) :: cp(N), dp(N), m
      !Forward
       cp(1) = c(1)/b(1)
       dp(1) = d(1)/b(1)
       do i=2, N
        m = b(i) - a(i)*cp(i-1)             
        cp(i) = c(i)/m                      
        dp(i) = (d(i) - a(i)*dp(i-1))/m     
       end do
        phi(N) = dp(N)
      !Backward
       do i=N-1, 1, -1
        phi(i) = dp(i) - cp(i)*phi(i+1)
       end do
    end subroutine thomas
end module thomas_module

   



