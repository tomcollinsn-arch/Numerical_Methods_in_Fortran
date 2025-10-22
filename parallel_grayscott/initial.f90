subroutine initial(m, u, v)
  !========================================
  ! A subroutine for assembling 2-Gaussians
  ! initial condition
  !========================================
  use header
  implicit none

  ! Variables as per assignment
  integer, intent(in) :: m
  type(Vector), intent(inout) :: u,v

  ! Loop counters: total, horizontal, vertical
  integer ::       irow,  i,          j
 
  ! mesh step, horizontal, vertical coordinates
  real(kind=rk) :: h, x, y
  ! 2*variance of Gaussians
  real(kind=rk), parameter :: v2 = 0.02_rk

  h = 1.0_rk/m

  allocate(u%xx(u%n))
  allocate(v%xx(v%n))

  ! Adapt for parallel: change irow = 1, n to irow = ibeg, iend
  ! so each initial cond. array only contains data in the rows relevant
  ! to that processes subsection of the problem

  do irow=u%ibeg,u%iend
     ! Calculate Cartesian index splitting
     j = (irow-1)/m + 1
     i = irow - (j-1)*m
     y = j*h
     x = i*h

     u%xx(irow) = 1.0_rk - 0.5_rk*exp(-(x-0.5_rk)**2/v2 -(y-0.5_rk)**2/v2) &
                         - 0.5_rk*exp(-(x-0.4_rk)**2/v2 -(y-0.6_rk)**2/v2)
     v%xx(irow) = 0.25_rk*exp(-(x-0.4_rk)**2/v2 -(y-0.4_rk)**2/v2)  &
                + 0.25_rk*exp(-(x-0.5_rk)**2/v2 -(y-0.6_rk)**2/v2)     
  end do

end subroutine initial
     
