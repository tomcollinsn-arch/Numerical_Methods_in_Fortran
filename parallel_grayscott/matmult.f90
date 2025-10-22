!------------------------------------------------------------------------
!
!  Subroutine to add a matrix by vector product in compressed row storage 
!  format, i.e to calculate b = b + alpha * A*u (sequential version).
!
!------------------------------------------------------------------------

subroutine Mat_Mult(A,alpha,u,b)

  use header
  implicit none
  
  !Initialise MPI
  include "mpif.h"

  type(Matrix), intent(in) :: A     ! Matrix to multiply with
  real(kind=rk), intent(in):: alpha ! Multiple of matrix
  type(Vector), intent(in) :: u     ! Input vector u
  type(Vector), intent(inout) :: b  ! Output vector b = b + alpha*A*u

  integer :: i,i_j,j                ! Indices
  real(kind=rk) :: Aurow            ! temp variable for (Au)(i)

  !MPI Variables
  integer :: ierr
 
  !sparse_gather variables
  integer :: m, nprocs, myproc, procwidth, start_s, end_s, start_r, end_r, sendproc, recvproc
  integer, dimension(4) :: req


!logic for which u entries are needed:
!The bandwidth is the width of 1 block, m. 
!e.g., process 6 then requires the u values corresponding to the blocks adjacent to process 6.
!It also must send its edge blocks to the adjacent processes
!Every process will non blocking send to its + 1 neighbour, receive from -1 neighbour, then repeat for -1, +1
!Then repeat for -1 neighbour
  
!In Q10 we will try to send the halos in the background, which we calculate the 
!row of u corresponding to the current processes' local information
!However to do this efficiently we need to change the structure with which we 
!save matrix A.

  !We compute the positions to send from and recv into, sending down u and recieving from above
  nprocs    = u%n / (u%iend - u%ibeg+ 1) !is integer
  procwidth = u%iend - u%ibeg + 1        !is integer
  myproc    = (u%iend / procwidth) - 1   !is integer
  m = nint(sqrt(real(u%n)))              !is integer  

  start_s = u%iend - m + 1             !Start index of u to send from
  end_s   = u%iend                     !End index of u to send from
  start_r = modulo(u%ibeg - m, u%n)      !Start index of u to receive into
  end_r   = modulo(u%ibeg - 2, u%n) + 1  !End index of u to receive into

  sendproc = modulo(myproc + 1, nprocs)
  recvproc = modulo(myproc - 1, nprocs)

  call MPI_ISend(u%xx(start_s:end_s), m, MPI_DOUBLE, sendproc, myproc,   MPI_COMM_WORLD, req(1), ierr)

  call MPI_IRecv(u%xx(start_r:end_r), m, MPI_DOUBLE, recvproc, recvproc, MPI_COMM_WORLD, req(2), ierr)

  !Repeat for send to up process, recv from down proc
  start_s = u%ibeg
  end_s   = u%ibeg + m - 1
  start_r = modulo(u%iend + 1, u%n)
  end_r   = modulo(u%iend + m, u%n)

  sendproc = modulo(myproc - 1, nprocs)
  recvproc = modulo(myproc + 1, nprocs)

  call MPI_ISend(u%xx(start_s:end_s), m, MPI_DOUBLE, sendproc, myproc,   MPI_COMM_WORLD, req(3), ierr)

  call MPI_IRecv(u%xx(start_r:end_r), m, MPI_DOUBLE, recvproc, recvproc, MPI_COMM_WORLD, req(4), ierr)
  
  !We need to gather u across all processes
  !We can either use MPI_Allgather or we can pass just the necessary parts of vectors
  !between the processes. Lets start with MPI_Allgather for simplicity.

  
  call MPI_Waitall(4, req, MPI_STATUSES_IGNORE, ierr)
!!!!!!!!debugging
!  call MPI_allgather(u%xx(u%ibeg:u%iend), u%iend - u%ibeg + 1, MPI_DOUBLE, u%xx, u%iend - u%ibeg + 1, MPI_DOUBLE, MPI_COMM_WORLD&
!, ierr)   
!!!!!!!!end debugging


  do i = u%ibeg,u%iend
    Aurow = 0.0_rk
    do i_j = A%ii(i), A%ii(i+1)-1
      j = A%jj(i_j)
    
      Aurow = Aurow + A%aa(i_j) * u%xx(j)
  
    end do
    b%xx(i) = b%xx(i) + alpha * Aurow
  end do
 
end subroutine Mat_Mult
