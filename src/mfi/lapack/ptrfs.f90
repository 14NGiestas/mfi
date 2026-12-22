module mfi_lapack_ptrfs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PTRFS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ptrfs:sptrfs]], [[f77_ptrfs:dptrfs]], [[f77_ptrfs:cptrfs]], [[f77_ptrfs:zptrfs]].
interface mfi_ptrfs
    module procedure :: mfi_sptrfs
    module procedure :: mfi_dptrfs
    module procedure :: mfi_cptrfs
    module procedure :: mfi_zptrfs
end interface

contains

!> Modern interface for [[f77_ptrfs:f77_ptrfs]].
!> See also: [[mfi_ptrfs]], [[f77_ptrfs]].
!> Refines the solution `x` (inout) of the positive definite tridiagonal
!> system \( A X = B \) using the factors `df`/`ef` from `mfi_pttrf`, and
!> estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds, one per right-hand side.
!>
!> `d`/`e` describe the original matrix (`n`/`n-1` elements; `d` is real, `e`
!> is complex for complex types) and `b` is not modified. `uplo` (default
!> `'U'`) selects the triangle for complex types.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sptrfs(d, e, df, ef, b, x, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: df(:)
    real(REAL32), intent(in) :: e(:)
    real(REAL32), intent(in) :: ef(:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(inout) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    work => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (size(e) < max(0,n-1) .or. size(ef) < max(0,n-1) .or. size(df) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ptrfs(n, nrhs, d, e, df, ef, b, ldb, x, ldx, ferr, berr, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptrfs:f77_ptrfs]].
!> See also: [[mfi_ptrfs]], [[f77_ptrfs]].
!> Refines the solution `x` (inout) of the positive definite tridiagonal
!> system \( A X = B \) using the factors `df`/`ef` from `mfi_pttrf`, and
!> estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds, one per right-hand side.
!>
!> `d`/`e` describe the original matrix (`n`/`n-1` elements; `d` is real, `e`
!> is complex for complex types) and `b` is not modified. `uplo` (default
!> `'U'`) selects the triangle for complex types.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dptrfs(d, e, df, ef, b, x, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: df(:)
    real(REAL64), intent(in) :: e(:)
    real(REAL64), intent(in) :: ef(:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(inout) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    work => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (size(e) < max(0,n-1) .or. size(ef) < max(0,n-1) .or. size(df) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ptrfs(n, nrhs, d, e, df, ef, b, ldb, x, ldx, ferr, berr, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptrfs:f77_ptrfs]].
!> See also: [[mfi_ptrfs]], [[f77_ptrfs]].
!> Refines the solution `x` (inout) of the positive definite tridiagonal
!> system \( A X = B \) using the factors `df`/`ef` from `mfi_pttrf`, and
!> estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds, one per right-hand side.
!>
!> `d`/`e` describe the original matrix (`n`/`n-1` elements; `d` is real, `e`
!> is complex for complex types) and `b` is not modified. `uplo` (default
!> `'U'`) selects the triangle for complex types.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cptrfs(d, e, df, ef, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: df(:)
    complex(REAL32), intent(in) :: e(:)
    complex(REAL32), intent(in) :: ef(:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(inout) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(e) < max(0,n-1) .or. size(ef) < max(0,n-1) .or. size(df) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ptrfs(local_uplo, n, nrhs, d, e, df, ef, b, ldb, x, ldx, ferr, berr, work, &
                          rwork, local_info)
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
        call mfi_error('f77_ptrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptrfs:f77_ptrfs]].
!> See also: [[mfi_ptrfs]], [[f77_ptrfs]].
!> Refines the solution `x` (inout) of the positive definite tridiagonal
!> system \( A X = B \) using the factors `df`/`ef` from `mfi_pttrf`, and
!> estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds, one per right-hand side.
!>
!> `d`/`e` describe the original matrix (`n`/`n-1` elements; `d` is real, `e`
!> is complex for complex types) and `b` is not modified. `uplo` (default
!> `'U'`) selects the triangle for complex types.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zptrfs(d, e, df, ef, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: df(:)
    complex(REAL64), intent(in) :: e(:)
    complex(REAL64), intent(in) :: ef(:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(inout) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(e) < max(0,n-1) .or. size(ef) < max(0,n-1) .or. size(df) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ptrfs(local_uplo, n, nrhs, d, e, df, ef, b, ldb, x, ldx, ferr, berr, work, &
                          rwork, local_info)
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
        call mfi_error('f77_ptrfs', local_info)
    end if
end subroutine
end module

