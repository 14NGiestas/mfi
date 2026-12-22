module mfi_lapack_tprfs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TPRFS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tprfs:stprfs]], [[f77_tprfs:dtprfs]], [[f77_tprfs:ctprfs]], [[f77_tprfs:ztprfs]].
interface mfi_tprfs
    module procedure :: mfi_stprfs
    module procedure :: mfi_dtprfs
    module procedure :: mfi_ctprfs
    module procedure :: mfi_ztprfs
end interface

contains

!> Modern interface for [[f77_tprfs:f77_tprfs]].
!> See also: [[mfi_tprfs]], [[f77_tprfs]].
!> Estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds of a computed solution `x` of the packed
!> triangular system \( A X = B \) (or \( A^T X = B \), \( A^H X = B \)),
!> one bound per right-hand side.
!>
!> `n` is taken from `size(b,1)` and `ap` must hold at least `n(n+1)/2`
!> elements. `uplo` (default `'U'`), `trans` (default `'N'`) and `diag`
!> (default `'N'`, non-unit) are validated. `ap`, `b` and `x` are not
!> modified.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_stprfs(ap, b, x, ferr, berr, uplo, trans, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(in) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    integer, pointer :: iwork(:)
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(b,1)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs .or. &
        int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64) .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_tprfs(local_uplo, local_trans, local_diag, n, nrhs, ap, b, ldb, x, ldx, &
                          ferr, berr, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tprfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tprfs:f77_tprfs]].
!> See also: [[mfi_tprfs]], [[f77_tprfs]].
!> Estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds of a computed solution `x` of the packed
!> triangular system \( A X = B \) (or \( A^T X = B \), \( A^H X = B \)),
!> one bound per right-hand side.
!>
!> `n` is taken from `size(b,1)` and `ap` must hold at least `n(n+1)/2`
!> elements. `uplo` (default `'U'`), `trans` (default `'N'`) and `diag`
!> (default `'N'`, non-unit) are validated. `ap`, `b` and `x` are not
!> modified.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dtprfs(ap, b, x, ferr, berr, uplo, trans, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(in) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    integer, pointer :: iwork(:)
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(b,1)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs .or. &
        int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64) .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_tprfs(local_uplo, local_trans, local_diag, n, nrhs, ap, b, ldb, x, ldx, &
                          ferr, berr, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tprfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tprfs:f77_tprfs]].
!> See also: [[mfi_tprfs]], [[f77_tprfs]].
!> Estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds of a computed solution `x` of the packed
!> triangular system \( A X = B \) (or \( A^T X = B \), \( A^H X = B \)),
!> one bound per right-hand side.
!>
!> `n` is taken from `size(b,1)` and `ap` must hold at least `n(n+1)/2`
!> elements. `uplo` (default `'U'`), `trans` (default `'N'`) and `diag`
!> (default `'N'`, non-unit) are validated. `ap`, `b` and `x` are not
!> modified.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_ctprfs(ap, b, x, ferr, berr, uplo, trans, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(in) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(b,1)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs .or. &
        int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64) .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_tprfs(local_uplo, local_trans, local_diag, n, nrhs, ap, b, ldb, x, ldx, &
                          ferr, berr, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tprfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tprfs:f77_tprfs]].
!> See also: [[mfi_tprfs]], [[f77_tprfs]].
!> Estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds of a computed solution `x` of the packed
!> triangular system \( A X = B \) (or \( A^T X = B \), \( A^H X = B \)),
!> one bound per right-hand side.
!>
!> `n` is taken from `size(b,1)` and `ap` must hold at least `n(n+1)/2`
!> elements. `uplo` (default `'U'`), `trans` (default `'N'`) and `diag`
!> (default `'N'`, non-unit) are validated. `ap`, `b` and `x` are not
!> modified.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_ztprfs(ap, b, x, ferr, berr, uplo, trans, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(in) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(b,1)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs .or. &
        int(n,int64)*(int(n,int64)+1)/2 > int(size(ap),int64) .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_tprfs(local_uplo, local_trans, local_diag, n, nrhs, ap, b, ldb, x, ldx, &
                          ferr, berr, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tprfs', local_info)
    end if
end subroutine
end module

