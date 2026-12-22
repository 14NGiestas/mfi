module mfi_lapack_gebd2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEBD2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gebd2:sgebd2]], [[f77_gebd2:dgebd2]], [[f77_gebd2:cgebd2]], [[f77_gebd2:zgebd2]].
interface mfi_gebd2
    module procedure :: mfi_sgebd2
    module procedure :: mfi_dgebd2
    module procedure :: mfi_cgebd2
    module procedure :: mfi_zgebd2
end interface

contains

!> Modern interface for [[f77_gebd2:f77_gebd2]].
!> See also: [[mfi_gebd2]], [[f77_gebd2]].
!> Reduces a general `m x n` matrix `a` to upper bidiagonal form
!> \( Q^T A Z = B \) with the diagonal `d` (`min(m,n)` elements) and
!> off-diagonal `e` (`min(m,n)-1`), storing the Householder vectors in
!> `a` and the reflectors in `tauq`/`taup` (`min(m,n)` each). Unblocked
!> form of `mfi_gebrd`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sgebd2(a, d, e, tauq, taup, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: d(:)
    real(REAL32), intent(out) :: e(:)
    real(REAL32), intent(out) :: tauq(:)
    real(REAL32), intent(out) :: taup(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, mn, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    mn = min(m,n)
    if (size(d) < mn .or. size(e) < max(0,mn-1) .or. size(tauq) < mn .or. size(taup) < mn) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,max(m,n))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gebd2(m, n, a, lda, d, e, tauq, taup, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebd2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebd2:f77_gebd2]].
!> See also: [[mfi_gebd2]], [[f77_gebd2]].
!> Reduces a general `m x n` matrix `a` to upper bidiagonal form
!> \( Q^T A Z = B \) with the diagonal `d` (`min(m,n)` elements) and
!> off-diagonal `e` (`min(m,n)-1`), storing the Householder vectors in
!> `a` and the reflectors in `tauq`/`taup` (`min(m,n)` each). Unblocked
!> form of `mfi_gebrd`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dgebd2(a, d, e, tauq, taup, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: d(:)
    real(REAL64), intent(out) :: e(:)
    real(REAL64), intent(out) :: tauq(:)
    real(REAL64), intent(out) :: taup(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, mn, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    mn = min(m,n)
    if (size(d) < mn .or. size(e) < max(0,mn-1) .or. size(tauq) < mn .or. size(taup) < mn) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,max(m,n))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gebd2(m, n, a, lda, d, e, tauq, taup, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebd2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebd2:f77_gebd2]].
!> See also: [[mfi_gebd2]], [[f77_gebd2]].
!> Reduces a general `m x n` matrix `a` to upper bidiagonal form
!> \( Q^T A Z = B \) with the diagonal `d` (`min(m,n)` elements) and
!> off-diagonal `e` (`min(m,n)-1`), storing the Householder vectors in
!> `a` and the reflectors in `tauq`/`taup` (`min(m,n)` each). Unblocked
!> form of `mfi_gebrd`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cgebd2(a, d, e, tauq, taup, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: d(:)
    real(REAL32), intent(out) :: e(:)
    complex(REAL32), intent(out) :: tauq(:)
    complex(REAL32), intent(out) :: taup(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, mn, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    mn = min(m,n)
    if (size(d) < mn .or. size(e) < max(0,mn-1) .or. size(tauq) < mn .or. size(taup) < mn) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,max(m,n))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gebd2(m, n, a, lda, d, e, tauq, taup, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebd2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebd2:f77_gebd2]].
!> See also: [[mfi_gebd2]], [[f77_gebd2]].
!> Reduces a general `m x n` matrix `a` to upper bidiagonal form
!> \( Q^T A Z = B \) with the diagonal `d` (`min(m,n)` elements) and
!> off-diagonal `e` (`min(m,n)-1`), storing the Householder vectors in
!> `a` and the reflectors in `tauq`/`taup` (`min(m,n)` each). Unblocked
!> form of `mfi_gebrd`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zgebd2(a, d, e, tauq, taup, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: d(:)
    real(REAL64), intent(out) :: e(:)
    complex(REAL64), intent(out) :: tauq(:)
    complex(REAL64), intent(out) :: taup(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, mn, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    mn = min(m,n)
    if (size(d) < mn .or. size(e) < max(0,mn-1) .or. size(tauq) < mn .or. size(taup) < mn) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,max(m,n))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gebd2(m, n, a, lda, d, e, tauq, taup, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebd2', local_info)
    end if
end subroutine
end module

