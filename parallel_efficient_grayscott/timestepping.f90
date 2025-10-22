subroutine timestepping(u,v,tau,T,F,k,Du,Dv)
  !=========================================
  ! Implement Heun method (Algorithm 1) here
  !=========================================
  use header
  implicit none

  !Input/output variables
  type(Vector), intent(inout) :: u, v
  real(kind=8), intent(in) :: tau, T, F, k, Du, Dv
  
  !Local variables
  integer :: l, procwidth, m
  type(Vector) :: ru, rv, ru_hat, rv_hat

  !Allocate and prepare ru, rv, ru_hat, rv_hat
  !We could also write ru = u to prepare ru, but this is more explicit

  procwidth = u%iend - u%ibeg + 1
  m = nint(sqrt(real(u%n)))

  allocate(ru%xx(procwidth + 2*m))
  allocate(rv%xx(procwidth + 2*m))
 
  ru%n = u%n
  rv%n = v%n
  ru%ibeg = u%ibeg
  rv%ibeg = v%ibeg
  ru%iend = u%iend
  rv%iend = v%iend
 
  allocate(ru_hat%xx(procwidth + 2*m))
  allocate(rv_hat%xx(procwidth + 2*m))
 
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
    call RHS(u, v, F, k, Du, Dv, ru, rv)
    !We use blas to compute uhat, vhat (which are written into u, v)
   
    !Instead of adding whole vectors, we only add the local range
    call daxpy(procwidth, tau, ru%xx(m + 1:m + procwidth), 1, u%xx(m + 1:m + procwidth), 1)
    call daxpy(procwidth, tau, rv%xx(m + 1:m + procwidth), 1, v%xx(m + 1:m + procwidth), 1)


    !Compute ru_hat, rv_hat 
    call RHS(u, v, F, k, Du, Dv, ru_hat, rv_hat)

    !Write ru_hat - ru into ru_hat, same for rv_hat, rv
    call daxpy(procwidth, -1.0_8, ru%xx(m+1:m+procwidth), 1, ru_hat%xx(m + 1:m + procwidth), 1)
    call daxpy(procwidth, -1.0_8, rv%xx(m+1:m+procwidth), 1, rv_hat%xx(m + 1:m + procwidth), 1)    

    
    !Compute u_{l+1}, v_{l+1}
    call daxpy(procwidth, 0.5_8 * tau, ru_hat%xx(m + 1:m + procwidth), 1, u%xx(m + 1:m + procwidth), 1) 
    call daxpy(procwidth, 0.5_8 * tau, rv_hat%xx(m + 1:m + procwidth), 1, v%xx(m + 1:m + procwidth), 1) 

  end do
    
end subroutine timestepping

