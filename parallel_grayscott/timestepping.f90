subroutine timestepping(u,v,tau,T,F,k,Du,Dv,Delta)
  !=========================================
  ! Implement Heun method (Algorithm 1) here
  !=========================================
  use header
  implicit none

  !Input/output variables
  type(Vector), intent(inout) :: u, v
  type(Matrix), intent(in) :: Delta
  real(kind=8), intent(in) :: tau, T, F, k, Du, Dv
  
  !Local variables
  integer :: l
  type(Vector) :: ru, rv, ru_hat, rv_hat

  !Allocate and prepare ru, rv, ru_hat, rv_hat

  allocate(ru%xx(u%n))
  allocate(rv%xx(v%n))
 
  ru%n = u%n
  rv%n = v%n
  ru%ibeg = u%ibeg
  rv%ibeg = v%ibeg
  ru%iend = u%iend
  rv%iend = v%iend
 
  allocate(ru_hat%xx(u%n))
  allocate(rv_hat%xx(v%n))
 
  ru_hat%n = u%n
  rv_hat%n = v%n
  ru_hat%ibeg = u%ibeg
  rv_hat%ibeg = v%ibeg
  ru_hat%iend = u%iend
  rv_hat%iend = v%iend

  !We assume tau divides T
  !We only compute the relevant (local) segments of vectors
  do l = 0, ceiling(T/tau) - 1
    !Compute ru, rv
    call RHS(u, v, F, k, Du, Dv, Delta, ru, rv)
    !We use blas to compute uhat, vhat (which are written into u, v)
    !Instead of adding whole vectors, we only add the local range
    call daxpy(u%iend - u%ibeg + 1, tau, ru%xx(ru%ibeg:ru%iend), 1, u%xx(u%ibeg:u%iend), 1)
    call daxpy(v%iend - v%ibeg + 1, tau, rv%xx(rv%ibeg:rv%iend), 1, v%xx(v%ibeg:v%iend), 1)

    !Compute ru_hat, rv_hat 
    call RHS(u, v, F, k, Du, Dv, Delta, ru_hat, rv_hat)

    !Write ru_hat - ru into ru, same for rv_hat, rv
    call daxpy(u%iend - u%ibeg + 1, -1.0_8, ru%xx(ru%ibeg:ru%iend), 1, ru_hat%xx(ru_hat%ibeg:ru_hat%iend), 1)
    call daxpy(v%iend - v%ibeg + 1, -1.0_8, rv%xx(rv%ibeg:rv%iend), 1, rv_hat%xx(rv_hat%ibeg:rv_hat%iend), 1)

    
    !Compute u_{l+1}, v_{l+1}
    call daxpy(u%iend - u%ibeg + 1, 0.5_8*tau, ru_hat%xx(ru%ibeg:ru%iend), 1, u%xx(u%ibeg:u%iend), 1) 
    call daxpy(v%iend - v%ibeg + 1, 0.5_8*tau, rv_hat%xx(rv%ibeg:rv%iend), 1, v%xx(v%ibeg:v%iend), 1) 
  end do
    
end subroutine timestepping

