module mfi_lapack_pbrfs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PBRFS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbrfs:spbrfs]], [[f77_pbrfs:dpbrfs]], [[f77_pbrfs:cpbrfs]], [[f77_pbrfs:zpbrfs]].
interface mfi_pbrfs
    module procedure :: mfi_spbrfs
    module procedure :: mfi_dpbrfs
    module procedure :: mfi_cpbrfs
    module procedure :: mfi_zpbrfs
end interface

contains

!> Modern interface for [[f77_pbrfs:f77_pbrfs]].
!> See also: [[mfi_pbrfs]], [[f77_pbrfs]].
!> Refines the solution `x` (inout) of the banded symmetric/Hermitian
!> positive definite linear system \( A X = B \) using the Cholesky
!> factorization `afb` (from `?pbtrf`) and estimates the componentwise
!> relative forward (`ferr`) and backward (`berr`) error bounds.
!>
!> `ab` is the original band matrix and `afb` the Cholesky factor, both
!> in band storage with `kd = size(ab,1)-1` super/subdiagonals.
!> `uplo` (default `'U'`) selects the triangle that was factorized.
!> `ab`, `afb` and `b` are not modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_spbrfs(ab, afb, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(in) :: afb(:,:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(inout) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    integer, pointer :: iwork(:)
    iwork => null()
    work => null()
    allocation_status = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldafb = max(1,size(afb,1))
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
    if (kd < 0 .or. size(afb,1) < kd+1 .or. size(afb,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pbrfs(local_uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx, ferr, berr, work, iwork, local_info)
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
        call mfi_error('f77_pbrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbrfs:f77_pbrfs]].
!> See also: [[mfi_pbrfs]], [[f77_pbrfs]].
!> Refines the solution `x` (inout) of the banded symmetric/Hermitian
!> positive definite linear system \( A X = B \) using the Cholesky
!> factorization `afb` (from `?pbtrf`) and estimates the componentwise
!> relative forward (`ferr`) and backward (`berr`) error bounds.
!>
!> `ab` is the original band matrix and `afb` the Cholesky factor, both
!> in band storage with `kd = size(ab,1)-1` super/subdiagonals.
!> `uplo` (default `'U'`) selects the triangle that was factorized.
!> `ab`, `afb` and `b` are not modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dpbrfs(ab, afb, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(in) :: afb(:,:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(inout) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    integer, pointer :: iwork(:)
    iwork => null()
    work => null()
    allocation_status = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldafb = max(1,size(afb,1))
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
    if (kd < 0 .or. size(afb,1) < kd+1 .or. size(afb,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pbrfs(local_uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx, ferr, berr, work, iwork, local_info)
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
        call mfi_error('f77_pbrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbrfs:f77_pbrfs]].
!> See also: [[mfi_pbrfs]], [[f77_pbrfs]].
!> Refines the solution `x` (inout) of the banded symmetric/Hermitian
!> positive definite linear system \( A X = B \) using the Cholesky
!> factorization `afb` (from `?pbtrf`) and estimates the componentwise
!> relative forward (`ferr`) and backward (`berr`) error bounds.
!>
!> `ab` is the original band matrix and `afb` the Cholesky factor, both
!> in band storage with `kd = size(ab,1)-1` super/subdiagonals.
!> `uplo` (default `'U'`) selects the triangle that was factorized.
!> `ab`, `afb` and `b` are not modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cpbrfs(ab, afb, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    complex(REAL32), intent(in) :: afb(:,:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(inout) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    rwork => null()
    work => null()
    allocation_status = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldafb = max(1,size(afb,1))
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
    if (kd < 0 .or. size(afb,1) < kd+1 .or. size(afb,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pbrfs(local_uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx, ferr, berr, work, rwork, local_info)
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
        call mfi_error('f77_pbrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbrfs:f77_pbrfs]].
!> See also: [[mfi_pbrfs]], [[f77_pbrfs]].
!> Refines the solution `x` (inout) of the banded symmetric/Hermitian
!> positive definite linear system \( A X = B \) using the Cholesky
!> factorization `afb` (from `?pbtrf`) and estimates the componentwise
!> relative forward (`ferr`) and backward (`berr`) error bounds.
!>
!> `ab` is the original band matrix and `afb` the Cholesky factor, both
!> in band storage with `kd = size(ab,1)-1` super/subdiagonals.
!> `uplo` (default `'U'`) selects the triangle that was factorized.
!> `ab`, `afb` and `b` are not modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zpbrfs(ab, afb, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    complex(REAL64), intent(in) :: afb(:,:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(inout) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    rwork => null()
    work => null()
    allocation_status = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldafb = max(1,size(afb,1))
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
    if (kd < 0 .or. size(afb,1) < kd+1 .or. size(afb,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pbrfs(local_uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx, ferr, berr, work, rwork, local_info)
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
        call mfi_error('f77_pbrfs', local_info)
    end if
end subroutine
end module

