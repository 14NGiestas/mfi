module mfi_lapack_gerfs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GERFS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gerfs:sgerfs]], [[f77_gerfs:dgerfs]], [[f77_gerfs:cgerfs]], [[f77_gerfs:zgerfs]].
interface mfi_gerfs
    module procedure :: mfi_sgerfs
    module procedure :: mfi_dgerfs
    module procedure :: mfi_cgerfs
    module procedure :: mfi_zgerfs
end interface

contains

!> Modern interface for [[f77_gerfs:f77_gerfs]].
!> See also: [[mfi_gerfs]], [[f77_gerfs]].
!> Refines the solution `x` (inout) of the general linear system
!> \( A X = B \) (or \( A^T X = B \) / \( A^H X = B \) for `trans='T'`/`'C'`)
!> using the LU factors `af`/`ipiv` (from `?getrf`) and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `trans` defaults to `'N'`. `a`, `af`, `b` and `ipiv` are not modified;
!> `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sgerfs(a, af, b, x, ipiv, ferr, berr, trans, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: af(:,:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    integer, pointer :: iwork(:)
    iwork => null()
    work => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldaf = max(1,size(af,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(a,1) < n .or. size(af,1) < n .or. size(af,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerfs(local_trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, local_info)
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
        call mfi_error('f77_gerfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerfs:f77_gerfs]].
!> See also: [[mfi_gerfs]], [[f77_gerfs]].
!> Refines the solution `x` (inout) of the general linear system
!> \( A X = B \) (or \( A^T X = B \) / \( A^H X = B \) for `trans='T'`/`'C'`)
!> using the LU factors `af`/`ipiv` (from `?getrf`) and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `trans` defaults to `'N'`. `a`, `af`, `b` and `ipiv` are not modified;
!> `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dgerfs(a, af, b, x, ipiv, ferr, berr, trans, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: af(:,:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    integer, pointer :: iwork(:)
    iwork => null()
    work => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldaf = max(1,size(af,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(a,1) < n .or. size(af,1) < n .or. size(af,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerfs(local_trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, local_info)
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
        call mfi_error('f77_gerfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerfs:f77_gerfs]].
!> See also: [[mfi_gerfs]], [[f77_gerfs]].
!> Refines the solution `x` (inout) of the general linear system
!> \( A X = B \) (or \( A^T X = B \) / \( A^H X = B \) for `trans='T'`/`'C'`)
!> using the LU factors `af`/`ipiv` (from `?getrf`) and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `trans` defaults to `'N'`. `a`, `af`, `b` and `ipiv` are not modified;
!> `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cgerfs(a, af, b, x, ipiv, ferr, berr, trans, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(in) :: af(:,:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    rwork => null()
    work => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldaf = max(1,size(af,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(a,1) < n .or. size(af,1) < n .or. size(af,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerfs(local_trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, local_info)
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
        call mfi_error('f77_gerfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerfs:f77_gerfs]].
!> See also: [[mfi_gerfs]], [[f77_gerfs]].
!> Refines the solution `x` (inout) of the general linear system
!> \( A X = B \) (or \( A^T X = B \) / \( A^H X = B \) for `trans='T'`/`'C'`)
!> using the LU factors `af`/`ipiv` (from `?getrf`) and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `trans` defaults to `'N'`. `a`, `af`, `b` and `ipiv` are not modified;
!> `x` is refined in place.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zgerfs(a, af, b, x, ipiv, ferr, berr, trans, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(in) :: af(:,:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    rwork => null()
    work => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldaf = max(1,size(af,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(a,1) < n .or. size(af,1) < n .or. size(af,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerfs(local_trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, local_info)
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
        call mfi_error('f77_gerfs', local_info)
    end if
end subroutine
end module

