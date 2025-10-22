subroutine RHS(u,v,F,k,Du,Dv,ru,rv)
  !==========================================
  ! Implement Gray-Scott right hand side here
  !==========================================
  use header
  implicit none
  
  !Input variables
  type(Vector), intent(in) :: u, v
  real(kind=8), intent(in) :: F, k, Du, Dv
  
  !Output variables
  type(Vector), intent(inout) :: ru, rv
  
  !Local variables
  integer :: m, a, b
  
  m = nint(sqrt(real(u%n)))
  
  !Instead of looping through whole vector for component-wise operations, we loop
  !through the relevant parts of each vector (thus assuming the rest is garbage)
  
  !Recall Mat_Mult also adds a vector b. Thus we can compute and add Du * Delta . u, Dv * Delta . v
  !outside of the loop
  !call Mat_Mult(A, alpha, u, b)
  !b <- alpha*Au + b
  ru%xx = 0.0_8
  rv%xx = 0.0_8

  !Different indexing as u, v are now shorter
  a = m+1
  b = m+1+u%iend-u%ibeg

  ru%xx(a:b) = -u%xx(a:b) * v%xx(a:b) * v%xx(a:b) +  F - F  * u%xx(a:b)
  rv%xx(a:b) =  u%xx(a:b) * v%xx(a:b) * v%xx(a:b) - (F + k) * v%xx(a:b)

  !Now we add Du * Delta . u, Dv * Delta . v to ru, rv respectively
  call Mat_Mult(Du, u, ru)
  call Mat_Mult(Dv, v, rv)

end subroutine RHS
