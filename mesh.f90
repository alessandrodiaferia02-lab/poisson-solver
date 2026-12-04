program mesh
implicit none
 integer :: n, i
 real(8) :: L, h
 real(8), allocatable :: x(:)
n=10
allocate (x(n))
L=2.0d-3
h=L/n
open(unit=10, file="mesh.txt", status="replace")  
do i=1, n
x(i)= (i-0.5d0)*h
 write(10, *)      i, x(i)                              
 end do
close(10)                                         
print *, x(:)
print *, "h = ", h
end program
