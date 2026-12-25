module mfi_lapack_hprfs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HPRFS.
!> Supports c, z.
!> See also:
!> [[f77_hprfs:chprfs]], [[f77_hprfs:zhprfs]].
interface mfi_hprfs
    module procedure :: mfi_chprfs
    module procedure :: mfi_zhprfs
end interface

contains

!> Modern interface for [[f77_hprfs:f77_hprfs]].
!> See also: [[mfi_hprfs]], [[f77_hprfs]].
!> Refines the solution `x` (inout) of a symmetric/Hermitian indefinite
!> linear system \( A X = B \) in packed storage using the factorization
!> `afp`/`ipiv` (from `?sptrf`/`?hptrf`) and estimates the componentwise
!> relative forward (`ferr`) and backward (`berr`) error bounds.
!>
!> `ap` and `afp` are packed triangular matrices (length >= `n*(n+1)/2`).
!> `n` is inferred from `size(ap)`. `uplo` (default `'U'`) selects the
!> triangle that was factorized. `ap`, `afp`, `b` and `ipiv` are not
!> modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_chprfs(ap, afp, b, x, ipiv, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    complex(REAL32), intent(in) :: afp(:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, apn, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    rwork => null()
    work => null()
    allocation_status = 0
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(afp) < n*(n+1)/2 .or. size(b,1) < n .or. size(x,1) < n .or. &
        size(x,2) < nrhs .or. size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hprfs(local_uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, local_info)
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
        call mfi_error('f77_hprfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hprfs:f77_hprfs]].
!> See also: [[mfi_hprfs]], [[f77_hprfs]].
!> Refines the solution `x` (inout) of a symmetric/Hermitian indefinite
!> linear system \( A X = B \) in packed storage using the factorization
!> `afp`/`ipiv` (from `?sptrf`/`?hptrf`) and estimates the componentwise
!> relative forward (`ferr`) and backward (`berr`) error bounds.
!>
!> `ap` and `afp` are packed triangular matrices (length >= `n*(n+1)/2`).
!> `n` is inferred from `size(ap)`. `uplo` (default `'U'`) selects the
!> triangle that was factorized. `ap`, `afp`, `b` and `ipiv` are not
!> modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zhprfs(ap, afp, b, x, ipiv, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    complex(REAL64), intent(in) :: afp(:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, apn, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    rwork => null()
    work => null()
    allocation_status = 0
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(afp) < n*(n+1)/2 .or. size(b,1) < n .or. size(x,1) < n .or. &
        size(x,2) < nrhs .or. size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hprfs(local_uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, local_info)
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
        call mfi_error('f77_hprfs', local_info)
    end if
end subroutine
end module

