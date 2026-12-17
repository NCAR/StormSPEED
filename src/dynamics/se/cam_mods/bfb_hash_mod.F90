module bfb_hash_mod
  !-----------------------------------------------------------------------------
  ! Bit-for-bit testing (HOMME_BFB_TESTING builds): exact fingerprints of fields at
  ! the dynamics/physics interface, so two runs (CPU and GPU) can be compared
  ! value for value at every coupling step, not only through history files.
  !
  ! Each field's hash folds the exact 64-bit pattern of every value, in the
  ! rank's fixed column order, into one 64-bit integer (rotate, then xor); the
  ! ranks' hashes are combined with a bitwise xor (MPI_BXOR), which does not depend
  ! on reduction order.  Two runs with the same decomposition print the same
  ! hash for a field exactly when every value of it is bitwise identical (up to a
  ! negligible chance of collision), except that -0.0 and +0.0 count as the same
  ! value: they are equal in every comparison, and CPU and GPU code can produce
  ! zeros of different sign.  Lines in the atm log:
  !   BFBHASH <label> <call> <field>=<16 hex digits> ...
  ! cime_config/bfb_cpu_gpu_compare.py compares them between the runs of a pair.
  !-----------------------------------------------------------------------------
  use shr_kind_mod, only: r8 => shr_kind_r8, i8 => shr_kind_i8
  implicit none
  private
  public :: bfb_hash_begin, bfb_hash_field, bfb_hash_end

  integer, parameter :: maxf = 64
  integer            :: nf = 0
  character(len=16)  :: fname(maxf)
  integer(i8)        :: hloc(maxf)
  character(len=32)  :: cur_label = ''
  integer, parameter :: maxlab = 8
  character(len=32)  :: labels(maxlab) = ''
  integer            :: ncalls(maxlab) = 0

contains

  subroutine bfb_hash_begin(label)
    ! Start a set of field hashes under this label (e.g. 'd_p state').
    character(len=*), intent(in) :: label
    cur_label = label
    nf = 0
  end subroutine bfb_hash_begin

  subroutine bfb_hash_field(name, a, n)
    ! Hash n values of a field (pass a contiguous array; sections are copied).
    character(len=*), intent(in) :: name
    integer,          intent(in) :: n
    real(r8),         intent(in) :: a(n)
    integer(i8) :: h
    integer     :: i
    integer(i8) :: bits
    integer(i8), parameter :: negzero = ibset(0_i8, 63)   ! bit pattern of -0.0
    if (nf >= maxf) return
    h = 1469598103934665603_i8
    do i = 1, n
       ! -0.0 and +0.0 are equal values (and equal for cprnc); hash them alike.
       ! Done on the bit pattern, which no optimizer can treat as a no-op.
       bits = transfer(a(i), 0_i8)
       if (bits == negzero) bits = 0_i8
       h = ieor(ishftc(h, 7), bits)
    end do
    nf = nf + 1
    fname(nf) = name
    hloc(nf)  = h
  end subroutine bfb_hash_field

  subroutine bfb_hash_end()
    ! Combine over all ranks and print one line (all ranks must call).
    use spmd_utils,  only: masterproc, mpicom
    use mpi,         only: mpi_bxor, mpi_integer8
    use cam_logfile, only: iulog
    integer(i8) :: hglob(maxf)
    integer     :: ierr, l, i
    character(len=4096) :: line
    hglob = 0_i8
    if (nf > 0) call mpi_allreduce(hloc, hglob, nf, mpi_integer8, mpi_bxor, mpicom, ierr)
    do l = 1, maxlab
       if (labels(l) == cur_label .or. labels(l) == '') exit
    end do
    l = min(l, maxlab)
    if (labels(l) == '') labels(l) = cur_label
    ncalls(l) = ncalls(l) + 1
    if (masterproc) then
       write(line, '(a,1x,a,1x,i0)') 'BFBHASH', trim(cur_label), ncalls(l)
       do i = 1, nf
          write(line, '(a,1x,a,a,z16.16)') trim(line), trim(fname(i)), '=', hglob(i)
       end do
       write(iulog, '(a)') trim(line)
    end if
    nf = 0
  end subroutine bfb_hash_end

end module bfb_hash_mod
