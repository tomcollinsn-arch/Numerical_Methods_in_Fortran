program grayscott
  ! ===================================
  ! Main program for solving
  ! 2-dimensional Gray-Scott equations
  ! (sequential version)
  ! ===================================
  
  use header
  implicit none

  !Include MPI
  include "mpif.h"

  ! Variables as per assignment
  integer :: m
  type(Vector) :: u, v, ufinal, vfinal
  real(kind=rk) :: tau, T, F, k, Du, Dv

  ! 2D problem size
  integer :: n
  ! Ticks for CPU timing
  real(kind=rk) :: t_start, t_finish

  !Additional variables
  integer :: ibeg, iend

  !MPI Variables
  integer :: ierr, nprocs, myid

  !Initialise MPI
  call MPI_Init(ierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD, myid, ierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD, nprocs, ierr)

  !Process 0 reads in parameters, prints them, and broadcasts to other processes
  !This is to prevent output being filled by each process, speeds up process by reducing file reads
  !and prevents processing blocking each other from reading the file input.dat
  if (myid == 0) then
     
    ! Set parameters
    open(unit=2, file="input.dat")
    read(2, *) m
    read(2, *) tau
    read(2, *) T
    read(2, *) F
    read(2, *) k
    read(2, *) Du
    read(2, *) Dv
    close(2)

    !Print parameters
    write(*, '(A,I5)')   'm  = ', m
    write(*, '(A,F7.3)') 'tau= ', tau
    write(*, '(A,F8.1)') 'T  = ', T
    write(*, '(A,F9.5)') 'F  = ', F
    write(*, '(A,F9.5)') 'k  = ', k
    write(*, '(A,ES11.3)')'Du = ', Du
    write(*, '(A,ES11.3)')'Dv = ', Dv
 
  end if

  call MPI_Bcast(m,   1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
  call MPI_Bcast(tau, 1, MPI_DOUBLE,  0, MPI_COMM_WORLD, ierr)
  call MPI_Bcast(T,   1, MPI_DOUBLE,  0, MPI_COMM_WORLD, ierr)
  call MPI_Bcast(F,   1, MPI_DOUBLE,  0, MPI_COMM_WORLD, ierr)
  call MPI_Bcast(k,   1, MPI_DOUBLE,  0, MPI_COMM_WORLD, ierr)
  call MPI_Bcast(Du,  1, MPI_DOUBLE,  0, MPI_COMM_WORLD, ierr)
  call MPI_Bcast(Dv,  1, MPI_DOUBLE,  0, MPI_COMM_WORLD, ierr)
  ! Local range of the current process
  n = m*m
  
  !Can't run if nprocs doesn't divide n
  if (modulo(n,nprocs) /= 0) then
    print*, "nprocs does not divide n"
    call MPI_Finalize(ierr)
    stop
  end if

  !Set up beginning and end of local data for each process
  ibeg = 1 + myid * n / nprocs
  iend = (myid + 1) * n / nprocs

  u%ibeg = ibeg
  u%iend = iend
  v%ibeg = ibeg
  v%iend = iend

  ! Initial guess
  u%n = n
  ! Sizes are important for correct allocation in initial
  v%n = n
  call initial(m,u,v)

  ! Run the Heun method
  call cpu_time(t_start)
  call timestepping(u,v, tau,T,F,k,Du,Dv)
  call cpu_time(t_finish)

  !Use full size arrays for output
  allocate(ufinal%xx(n), vfinal%xx(n))
  ufinal%n = u%n
  vfinal%n = v%n
  ufinal%ibeg = ibeg
  vfinal%ibeg = ibeg
  ufinal%iend = iend
  vfinal%iend = iend

    !We need to gather the other solutions...
  call MPI_Allgather(u%xx(m+1:m + iend - ibeg), u%iend - u%ibeg + 1, MPI_DOUBLE, ufinal%xx, u%iend - u%ibeg + 1,&
 MPI_DOUBLE, MPI_COMM_WORLD, ierr)
  call MPI_Allgather(v%xx(m+1:m + ibeg - iend), v%iend - v%ibeg + 1, MPI_DOUBLE, vfinal%xx, v%iend - v%ibeg + 1,&
 MPI_DOUBLE, MPI_COMM_WORLD, ierr)
 
  !Only need 1 process to save
  if (myid == 0) then
    write(*, '(A,F17.12)') 'u_{n/2,n}     = ', ufinal%xx(m/2+(m-1)*m)
    write(*, '(A,F8.4)')  'total cpu time = ', t_finish - t_start
    call save_fields(ufinal,vfinal,'solution.dat')
  end if

  deallocate(ufinal%xx, vfinal%xx, u%xx, v%xx)


  call MPI_Finalize(ierr)
end program grayscott
