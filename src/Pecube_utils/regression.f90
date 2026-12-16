
!--------------------------------------------------------------------------------------------

subroutine regression (x,y,n,xmean,ymean,intercept,slope)

! this routine is used to calculate the means, intercept and slope
! of the regression between two datasets of length n stored in x and y

  implicit none

  integer n
  real*4 x(n),y(n),xmean,ymean,intercept,slope

  xmean=sum(x)/n
  ymean=sum(y)/n
  slope=sum((x-xmean)*(y-ymean))/sum((x-xmean)**2)
  intercept=ymean-xmean*slope

  return
end
