subroutine RHS(u,v,F,k,Du,Dv,Delta,ru,rv)
  !==========================================
  ! Implement Gray-Scott right hand side here
  !==========================================
  use header
  implicit none
  
  !Input variables
  type(Vector), intent(in) :: u, v
  type(Matrix), intent(in) :: Delta
  real(kind=8), intent(in) :: F, k, Du, Dv
  
  !Output variables
  type(Vector), intent(inout) :: ru, rv
  
  !Instead of looping through whole vector for component-wise operations, we loop
  !through the relevant parts of each vector (thus assuming the rest is garbage)
  
  !Recall Mat_Mult also adds a vector b. Thus we can compute and add Du * Delta . u, Dv * Delta . v
  !after the axpy logic
  
  !b <- alpha*Au + b

  !Reals are automatically cast to array size

  ru%xx(u%ibeg:u%iend) = -u%xx(u%ibeg:u%iend) * v%xx(v%ibeg:v%iend) * v%xx(v%ibeg:v%iend) + F - F * u%xx(u%ibeg:u%iend)

  rv%xx(u%ibeg:u%iend) = u%xx(u%ibeg:u%iend) * v%xx(v%ibeg:v%iend) * v%xx(v%ibeg:v%iend) - (F + k) * v%xx(v%ibeg:v%iend)


  !Now we add Du * Delta . u, Dv * Delta . v to ru, rv respectively
  call Mat_Mult(Delta, Du, u, ru)
  call Mat_Mult(Delta, Dv, v, rv)

end subroutine RHS
