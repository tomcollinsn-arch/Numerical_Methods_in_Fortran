!------------------------------------------------------------------------
!
!  Subroutine to add a matrix by vector product in compressed row storage 
!  format, i.e to calculate b = b + alpha * A*u (sequential version).
!
!------------------------------------------------------------------------

subroutine Mat_Mult(alpha,u,b)

  use header
  implicit none
  
  !Initialise MPI
  include "mpif.h"

  real(kind=rk), intent(in):: alpha ! Multiple of matrix
  type(Vector), intent(in) :: u     ! Input vector u
  type(Vector), intent(inout) :: b  ! Output vector b = b + alpha*A*u

  integer :: icol, irow

  !MPI Variables
  integer :: ierr
 
  !sparse_gather variables
  integer :: m, nprocs, myproc, procwidth, sendproc, recvproc
  integer, dimension(4) :: req
  
  
  real(kind=8) :: scale

  !Lets skip using the matrix altogether. It has a regular structure so we can apply the
  !2nd order approximation stencil on the 2d state space:
  !Pseudocode:
  !do j = beg, end
  !  do i = beg, end
  !    b(i, j) = -4 * u(i, j) + u(i + 1, j) + u(i - 1, j) + u(i, j + 1) + u(i, j - 1)
  !  end do
  !end do
  !Now recall we use a 1D indexing so need to adapt b(i, j) -> b(r)
  !This is <=> r = i + (j-1)m
  !Drawing out the stencil, we can produce a formula (involving modulus for periodic BCs)

  !Secondly we change the size of each array u, v to be n/nprocs + 2m. This is the minimum
  !size required. We store u, v as (h_1, ..., h_m, u_local_1, ..., u_local_(n/nprocs), h_m+1, ..., h_2m)
  !Where h_i is halo index i. This way each process has 2 halo buffers
  !Therefore each process sends its first m local entries up, and last m local entries down

  !Sending down
  scale = alpha * u%n

  nprocs    = u%n / (u%iend - u%ibeg + 1) !is integer

  procwidth = u%iend - u%ibeg + 1        !is integer
  myproc    = (u%iend / procwidth) - 1   !is integer
  m = nint(sqrt(real(u%n)))              !is integer  

  sendproc = modulo(myproc + 1, nprocs)
  recvproc = modulo(myproc - 1, nprocs)
  



  call MPI_ISend(u%xx(procwidth + 1:procwidth + m), m, MPI_DOUBLE, sendproc, myproc,   MPI_COMM_WORLD, req(1), ierr)

  call MPI_IRecv(u%xx(1:m), m, MPI_DOUBLE, recvproc, recvproc, MPI_COMM_WORLD, req(2), ierr)

  !Repeat for send to up process, recv from down proc
  !Note we are sending in opposite direction so can just swap sendproc and recvproc

  call MPI_ISend(u%xx(m + 1:2 * m), m, MPI_DOUBLE, recvproc, myproc, MPI_COMM_WORLD, req(3), ierr)

  call MPI_IRecv(u%xx(procwidth + m + 1:procwidth + 2 * m), m, MPI_DOUBLE, sendproc, sendproc, MPI_COMM_WORLD, req(4), ierr)

  !Local only stencils

  do irow = 1, (procwidth / m) - 2
    do icol = 2, m-1
      b%xx(m + icol + irow * m) = b%xx(m + icol + irow * m) + scale * (-4.0_8 * u%xx(m + icol + irow * m) + &
                                  u%xx(m + icol + 1 + irow * m) + &
                                  u%xx(m + icol - 1 + irow * m) + &
                                  u%xx(m + icol + (irow-1) * m) + &
                                  u%xx(m + icol + (irow+1) * m))
    end do
  end do

  !Wait until all send/recvs have finished
  !By computing the stencils requiring only local data, we can hide the 
  !data sends behind the computation
  call MPI_Waitall(4, req, MPI_STATUSES_IGNORE, ierr)

  !Now do the edge rows (as we have received halo data)
  !irow = 0
  do icol = 2, m-1
    b%xx(m + icol) = b%xx(m + icol) + scale * (-4.0_8 * u%xx(m + icol) + &
                     u%xx(m + icol + 1) + &
                     u%xx(m + icol - 1) + &
                     u%xx(icol) + & !Halo row
                     u%xx(m + icol + m))
  end do
  !irow = (procwidth/m) - 1
  do icol = 2, m-1
    b%xx(icol + procwidth) = b%xx(icol + procwidth) + scale * (-4.0_8 * u%xx(icol + procwidth) + &
                             u%xx(icol + procwidth + 1) + &
                             u%xx(icol + procwidth - 1) + &
                             u%xx(icol + procwidth - m) + &
                             u%xx(icol + procwidth + m)) !Halo row
   end do


  !Now finally do edge columns. Firstly, icol = 1, i.e. left of this is col m, right is col 2
  do irow = 0, (procwidth / m) - 1
    b%xx((irow + 1) * m + 1) =   b%xx(m + 1 + irow * m) + scale * (-4.0_8 * u%xx((irow + 1) * m + 1) + &
                                  u%xx((irow + 1) * m + 2)     + &
                                  u%xx((irow + 2) * m)     + &
                                  u%xx(irow * m + 1) + &
                                  u%xx((irow+2) * m + 1))
  end do
  !Now do icol = m, i.e. left of this is col m-1, right is col 1
  do irow = 0, (procwidth / m) - 1
    b%xx((irow + 2) * m) =   b%xx((irow+2)*m) + scale * (-4.0_8 * u%xx((irow+2) * m) + &
                                  u%xx((irow+1) * m + 1)     + &
                                  u%xx((irow+2) * m - 1) + &
                                  u%xx((irow+1) * m) + &
                                  u%xx((irow+3) * m))
  end do
  
end subroutine Mat_Mult
