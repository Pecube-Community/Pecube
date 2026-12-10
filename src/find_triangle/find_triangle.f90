
!----------------------

subroutine find_triangle(xp,yp,x,y,icon,neigh,nt,np,it)

implicit none

integer np,nt,it,i,j
double precision xp,yp,x1,x2,y1,y2
double precision x(np),y(np)
integer icon(3,nt),neigh(3,nt)

2 continue

do i=1,3
x1=x(icon(i,it))
y1=y(icon(i,it))
j=mod(i,3)+1
x2=x(icon(j,it))
y2=y(icon(j,it))
if ((x2-x1)*(yp-y1)-(y2-y1)*(xp-x1).lt.0.d0) goto 1
enddo
return

1 continue
it=neigh(i,it)
if (it.eq.0) stop 'error in find_triangle'
goto 2

end subroutine find_triangle
