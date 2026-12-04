program thomas_test
 implicit none !fondamentale per evitare che il sistema assegni variabili a caso
  integer :: n   !n di equazioni
  real(8) :: a(4), b(4), c(4), d(4) !vettori dei coefficienti delle diagonali e del termine noto
  real(8) :: x(4) !vettore delle soluzioni
 n = 4
 a = (/ 0.d0, -1.d0, -1.d0, -1.d0 /)  !vettore dei coefficienti della sotto-diagonale
 b = 4.d0  !vettore dei coefficienti della diagonale princ
 c = (/ -1.d0, -1.d0, -1.d0, 0.d0 /)  !vettore dei coefficienti della sopra-diagonale
 d = (/ 2.d0, 4.d0, 6.d0, 13.d0 /)
 call thomas(n, a, b, c, d, x)
 print *, "x = ", x(:)
 contains
  subroutine thomas(n, a, b, c, d, x)
   implicit none
   integer, intent(in) :: n      !dichiari input interi
   real(8), intent(in) :: a(n), b(n), c(n), d(n)
   real(8), intent(out) :: x(n)    !dichiari output
   integer :: i
   real(8) :: cp(n), dp(n), m       !var locali
   cp(1) = c(1)/b(1)
   dp(1) = d(1)/b(1)
   do i=2, n       !andata
    m = b(i) - a(i)*cp(i-1)  !coeff che moltiplica x(i) dopo aver sostituito la riga precedente
    cp(i) = c(i)/m         !coeff che moltiplica la sopra-diag dopo sostituzione e divisione
    dp(i) = (d(i)-a(i)*dp(i-1))/m         !" " " il termine noto " " " "
   end do
   x(n) = dp(n)
   do i=n-1, 1, -1       !ritorno
    x(i) = dp(i) - cp(i)*x(i+1)
   end do
 end subroutine thomas
end program
   



