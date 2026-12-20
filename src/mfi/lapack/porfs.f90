module mfi_lapack_porfs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PORFS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_porfs:sporfs]], [[f77_porfs:dporfs]], [[f77_porfs:cporfs]], [[f77_porfs:zporfs]].
interface mfi_porfs
    module procedure :: mfi_sporfs
    module procedure :: mfi_dporfs
    module procedure :: mfi_cporfs
    module procedure :: mfi_zporfs
end interface

contains

!> Modern interface for [[f77_porfs:f77_porfs]].
!> See also: [[mfi_porfs]], [[f77_porfs]].
!> Refines the solution `x` (inout) of the positive definite linear system
!> \( A X = B \) using the Cholesky factor `af` (from `?potrf`) and
!> estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds, one per right-hand side.
!>
!> `uplo` (default `'U'`) selects the triangle that was factorized.
!> `a` and `b` are not modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention (`> 0`: the i-th diagonal element
!> of `af` is zero); MFI's own errors are `-1000` (allocation failure)
!> and `-1001` (invalid wrapper argument).
pure subroutine mfi_sporfs(a, af, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: af(:,:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(inout) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    integer, pointer :: iwork(:)
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldaf = max(1,size(af,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (size(a,1) < n .or. size(af,1) < n .or. size(af,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_porfs(local_uplo, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx, &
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
        call mfi_error('f77_porfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_porfs:f77_porfs]].
!> See also: [[mfi_porfs]], [[f77_porfs]].
!> Refines the solution `x` (inout) of the positive definite linear system
!> \( A X = B \) using the Cholesky factor `af` (from `?potrf`) and
!> estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds, one per right-hand side.
!>
!> `uplo` (default `'U'`) selects the triangle that was factorized.
!> `a` and `b` are not modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention (`> 0`: the i-th diagonal element
!> of `af` is zero); MFI's own errors are `-1000` (allocation failure)
!> and `-1001` (invalid wrapper argument).
pure subroutine mfi_dporfs(a, af, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: af(:,:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(inout) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    integer, pointer :: iwork(:)
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldaf = max(1,size(af,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (size(a,1) < n .or. size(af,1) < n .or. size(af,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_porfs(local_uplo, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx, &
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
        call mfi_error('f77_porfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_porfs:f77_porfs]].
!> See also: [[mfi_porfs]], [[f77_porfs]].
!> Refines the solution `x` (inout) of the positive definite linear system
!> \( A X = B \) using the Cholesky factor `af` (from `?potrf`) and
!> estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds, one per right-hand side.
!>
!> `uplo` (default `'U'`) selects the triangle that was factorized.
!> `a` and `b` are not modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention (`> 0`: the i-th diagonal element
!> of `af` is zero); MFI's own errors are `-1000` (allocation failure)
!> and `-1001` (invalid wrapper argument).
pure subroutine mfi_cporfs(a, af, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(in) :: af(:,:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(inout) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldaf = max(1,size(af,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (size(a,1) < n .or. size(af,1) < n .or. size(af,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_porfs(local_uplo, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx, &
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
        call mfi_error('f77_porfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_porfs:f77_porfs]].
!> See also: [[mfi_porfs]], [[f77_porfs]].
!> Refines the solution `x` (inout) of the positive definite linear system
!> \( A X = B \) using the Cholesky factor `af` (from `?potrf`) and
!> estimates the componentwise relative forward (`ferr`) and backward
!> (`berr`) error bounds, one per right-hand side.
!>
!> `uplo` (default `'U'`) selects the triangle that was factorized.
!> `a` and `b` are not modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention (`> 0`: the i-th diagonal element
!> of `af` is zero); MFI's own errors are `-1000` (allocation failure)
!> and `-1001` (invalid wrapper argument).
pure subroutine mfi_zporfs(a, af, b, x, ferr, berr, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(in) :: af(:,:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(inout) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldaf = max(1,size(af,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (size(a,1) < n .or. size(af,1) < n .or. size(af,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_porfs(local_uplo, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx, &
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
        call mfi_error('f77_porfs', local_info)
    end if
end subroutine
end module

