module mfi_lapack_gtrfs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GTRFS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gtrfs:sgtrfs]], [[f77_gtrfs:dgtrfs]], [[f77_gtrfs:cgtrfs]], [[f77_gtrfs:zgtrfs]].
interface mfi_gtrfs
    module procedure :: mfi_sgtrfs
    module procedure :: mfi_dgtrfs
    module procedure :: mfi_cgtrfs
    module procedure :: mfi_zgtrfs
end interface

contains

!> Modern interface for [[f77_gtrfs:f77_gtrfs]].
!> See also: [[mfi_gtrfs]], [[f77_gtrfs]].
!> Refines the solution `x` (inout) of the tridiagonal system
!> \( A X = B \) (or \( A^T X = B \), \( A^H X = B \)) using the factors
!> `dlf`/`df`/`duf`/`du2`/`ipiv` from `mfi_gttrf`, and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `dl`/`d`/`du` describe the original matrix (`n-1`/`n`/`n-1` elements)
!> and `trans` defaults to `'N'`. `b` is not modified; `x` is refined in
!> place; the factors are not modified.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sgtrfs(dl, d, du, dlf, df, duf, du2, ipiv, b, x, ferr, berr, trans, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: dl(:)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: du(:)
    real(REAL32), intent(in) :: dlf(:)
    real(REAL32), intent(in) :: df(:)
    real(REAL32), intent(in) :: duf(:)
    real(REAL32), intent(in) :: du2(:)
    real(REAL32), intent(in) :: b(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(inout) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    integer, pointer :: iwork(:)
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(dlf) < max(0,n-1) .or. size(duf) < max(0,n-1) .or. &
        size(df) < n .or. size(du2) < max(0,n-2) .or. size(ipiv) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gtrfs(local_trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, &
                          x, ldx, ferr, berr, work, iwork, local_info)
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
        call mfi_error('f77_gtrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtrfs:f77_gtrfs]].
!> See also: [[mfi_gtrfs]], [[f77_gtrfs]].
!> Refines the solution `x` (inout) of the tridiagonal system
!> \( A X = B \) (or \( A^T X = B \), \( A^H X = B \)) using the factors
!> `dlf`/`df`/`duf`/`du2`/`ipiv` from `mfi_gttrf`, and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `dl`/`d`/`du` describe the original matrix (`n-1`/`n`/`n-1` elements)
!> and `trans` defaults to `'N'`. `b` is not modified; `x` is refined in
!> place; the factors are not modified.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dgtrfs(dl, d, du, dlf, df, duf, du2, ipiv, b, x, ferr, berr, trans, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: dl(:)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: du(:)
    real(REAL64), intent(in) :: dlf(:)
    real(REAL64), intent(in) :: df(:)
    real(REAL64), intent(in) :: duf(:)
    real(REAL64), intent(in) :: du2(:)
    real(REAL64), intent(in) :: b(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(inout) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    integer, pointer :: iwork(:)
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(dlf) < max(0,n-1) .or. size(duf) < max(0,n-1) .or. &
        size(df) < n .or. size(du2) < max(0,n-2) .or. size(ipiv) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gtrfs(local_trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, &
                          x, ldx, ferr, berr, work, iwork, local_info)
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
        call mfi_error('f77_gtrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtrfs:f77_gtrfs]].
!> See also: [[mfi_gtrfs]], [[f77_gtrfs]].
!> Refines the solution `x` (inout) of the tridiagonal system
!> \( A X = B \) (or \( A^T X = B \), \( A^H X = B \)) using the factors
!> `dlf`/`df`/`duf`/`du2`/`ipiv` from `mfi_gttrf`, and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `dl`/`d`/`du` describe the original matrix (`n-1`/`n`/`n-1` elements)
!> and `trans` defaults to `'N'`. `b` is not modified; `x` is refined in
!> place; the factors are not modified.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cgtrfs(dl, d, du, dlf, df, duf, du2, ipiv, b, x, ferr, berr, trans, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: dl(:)
    complex(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: du(:)
    complex(REAL32), intent(in) :: dlf(:)
    complex(REAL32), intent(in) :: df(:)
    complex(REAL32), intent(in) :: duf(:)
    complex(REAL32), intent(in) :: du2(:)
    complex(REAL32), intent(in) :: b(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL32), intent(inout) :: x(:,:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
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
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(dlf) < max(0,n-1) .or. size(duf) < max(0,n-1) .or. &
        size(df) < n .or. size(du2) < max(0,n-2) .or. size(ipiv) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gtrfs(local_trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, &
                          x, ldx, ferr, berr, work, rwork, local_info)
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
        call mfi_error('f77_gtrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtrfs:f77_gtrfs]].
!> See also: [[mfi_gtrfs]], [[f77_gtrfs]].
!> Refines the solution `x` (inout) of the tridiagonal system
!> \( A X = B \) (or \( A^T X = B \), \( A^H X = B \)) using the factors
!> `dlf`/`df`/`duf`/`du2`/`ipiv` from `mfi_gttrf`, and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `dl`/`d`/`du` describe the original matrix (`n-1`/`n`/`n-1` elements)
!> and `trans` defaults to `'N'`. `b` is not modified; `x` is refined in
!> place; the factors are not modified.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zgtrfs(dl, d, du, dlf, df, duf, du2, ipiv, b, x, ferr, berr, trans, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: dl(:)
    complex(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: du(:)
    complex(REAL64), intent(in) :: dlf(:)
    complex(REAL64), intent(in) :: df(:)
    complex(REAL64), intent(in) :: duf(:)
    complex(REAL64), intent(in) :: du2(:)
    complex(REAL64), intent(in) :: b(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL64), intent(inout) :: x(:,:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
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
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(dlf) < max(0,n-1) .or. size(duf) < max(0,n-1) .or. &
        size(df) < n .or. size(du2) < max(0,n-2) .or. size(ipiv) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gtrfs(local_trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, &
                          x, ldx, ferr, berr, work, rwork, local_info)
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
        call mfi_error('f77_gtrfs', local_info)
    end if
end subroutine
end module

