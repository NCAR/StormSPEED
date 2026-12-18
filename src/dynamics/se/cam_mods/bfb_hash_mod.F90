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
  !
  ! Run-time debugging, no rebuild: a file 'bfb_hash_debug' in the run directory,
  ! read once, with lines
  !   ranks                                 -> also print each rank's hash:
  !                                            BFBRANK <label> <call> <field> <rank> <hex>
  !   dump <label> <call> <field> <rank>    -> that rank writes the field's values to
  !                                            bfb_dump.<label>.<call>.<field>.r<rank>.txt
  !                                            (local index, bit pattern, value)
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
  integer            :: cur_call = 0
  integer, parameter :: maxlab = 8
  character(len=32)  :: labels(maxlab) = ''
  integer            :: ncalls(maxlab) = 0

  ! run-time debugging (bfb_hash_debug)
  logical            :: dbg_read  = .false.
  logical            :: dbg_ranks = .false.
  integer, parameter :: maxdump = 8
  integer            :: ndump = 0
  character(len=32)  :: dump_label(maxdump), dump_field(maxdump)
  integer            :: dump_call(maxdump), dump_rank(maxdump)

contains

  subroutine read_debug()
    ! Read bfb_hash_debug once (every rank reads the same small file).
    integer :: u, ios, c, r
    character(len=256) :: line
    character(len=32)  :: w1, w2, w4
    dbg_read = .true.
    open(newunit=u, file='bfb_hash_debug', status='old', action='read', iostat=ios)
    if (ios /= 0) return
    do
       read(u, '(a)', iostat=ios) line
       if (ios /= 0) exit
       w1 = ''
       read(line, *, iostat=ios) w1
       if (trim(w1) == 'ranks') then
          dbg_ranks = .true.
       else if (trim(w1) == 'dump' .and. ndump < maxdump) then
          read(line, *, iostat=ios) w1, w2, c, w4, r
          if (ios == 0) then
             ndump = ndump + 1
             dump_label(ndump) = w2; dump_call(ndump) = c
             dump_field(ndump) = w4; dump_rank(ndump) = r
          end if
       end if
    end do
    close(u)
  end subroutine read_debug

  subroutine bfb_hash_begin(label)
    ! Start a set of field hashes under this label (e.g. 'd_p_state').
    character(len=*), intent(in) :: label
    integer :: l
    if (.not. dbg_read) call read_debug()
    cur_label = label
    nf = 0
    do l = 1, maxlab
       if (labels(l) == cur_label .or. labels(l) == '') exit
    end do
    l = min(l, maxlab)
    if (labels(l) == '') labels(l) = cur_label
    ncalls(l) = ncalls(l) + 1
    cur_call = ncalls(l)
  end subroutine bfb_hash_begin

  subroutine bfb_hash_field(name, a, n)
    ! Hash n values of a field (pass a contiguous array; sections are copied).
    use spmd_utils, only: iam
    character(len=*), intent(in) :: name
    integer,          intent(in) :: n
    real(r8),         intent(in) :: a(n)
    integer(i8) :: h
    integer(i8) :: bits
    integer(i8), parameter :: negzero = ibset(0_i8, 63)   ! bit pattern of -0.0
    integer     :: i, d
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
    do d = 1, ndump
       if (trim(dump_label(d)) == trim(cur_label) .and. dump_call(d) == cur_call .and. &
           trim(dump_field(d)) == trim(name) .and. dump_rank(d) == iam) call dump_values(name, a, n)
    end do
  end subroutine bfb_hash_field

  subroutine dump_values(name, a, n)
    use spmd_utils, only: iam
    character(len=*), intent(in) :: name
    integer,          intent(in) :: n
    real(r8),         intent(in) :: a(n)
    integer :: u, i
    character(len=256) :: fn
    write(fn, '(a,a,a,i0,a,a,a,i0,a)') 'bfb_dump.', trim(cur_label), '.', cur_call, '.', &
         trim(name), '.r', iam, '.txt'
    open(newunit=u, file=trim(fn), status='replace', action='write')
    do i = 1, n
       write(u, '(i8,1x,z16.16,1x,es25.17)') i, transfer(a(i), 0_i8), a(i)
    end do
    close(u)
  end subroutine dump_values

  subroutine bfb_hash_end()
    ! Combine over all ranks and print one line (all ranks must call).
    use spmd_utils,  only: masterproc, mpicom, npes
    use mpi,         only: mpi_bxor, mpi_integer8
    use cam_logfile, only: iulog
    integer(i8) :: hglob(maxf)
    integer(i8), allocatable :: hall(:,:)
    integer     :: ierr, i, r
    character(len=4096) :: line
    hglob = 0_i8
    if (nf > 0) call mpi_allreduce(hloc, hglob, nf, mpi_integer8, mpi_bxor, mpicom, ierr)
    if (dbg_ranks .and. nf > 0) then
       allocate(hall(maxf, 0:npes-1))
       hall = 0_i8
       call mpi_gather(hloc, maxf, mpi_integer8, hall, maxf, mpi_integer8, 0, mpicom, ierr)
    end if
    if (masterproc) then
       write(line, '(a,1x,a,1x,i0)') 'BFBHASH', trim(cur_label), cur_call
       do i = 1, nf
          write(line, '(a,1x,a,a,z16.16)') trim(line), trim(fname(i)), '=', hglob(i)
       end do
       write(iulog, '(a)') trim(line)
       if (dbg_ranks .and. nf > 0) then
          do i = 1, nf
             do r = 0, npes-1
                write(iulog, '(a,1x,a,1x,i0,1x,a,1x,i0,1x,z16.16)') 'BFBRANK', trim(cur_label), &
                     cur_call, trim(fname(i)), r, hall(i, r)
             end do
          end do
       end if
    end if
    if (allocated(hall)) deallocate(hall)
    nf = 0
  end subroutine bfb_hash_end

end module bfb_hash_mod
