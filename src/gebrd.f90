module mfi_lapack_gebrd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEBRD.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gebrd:sgebrd]], [[f77_gebrd:dgebrd]], [[f77_gebrd:cgebrd]], [[f77_gebrd:zgebrd]].
interface mfi_gebrd
    module procedure :: mfi_sgebrd
    module procedure :: mfi_dgebrd
    module procedure :: mfi_cgebrd
    module procedure :: mfi_zgebrd
end interface

contains

!> Modern interface for [[f77_gebrd:f77_gebrd]].
!> See also: [[mfi_gebrd]], [[f77_gebrd]].
!> Reduces a general `m x n` matrix `a` to bidiagonal form:
!> `d` receives the diagonal and `e` the off-diagonal (superdiagonal if
!> m >= n, subdiagonal otherwise; both real for all types), `tauq`/`taup` (optional) the Householder scalars, and `a` is
!> overwritten with the reflectors.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `d`/`e`/`tauq`/`taup`).
pure subroutine mfi_sgebrd(a, d, e, tauq, taup, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: d(:)
    real(REAL32), intent(out) :: e(:)
    real(REAL32), intent(out), optional, target :: tauq(:), taup(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tauq(:), local_taup(:), work(:)
    real(REAL32) :: s_work(1)
    local_tauq => null()
    local_taup => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    if (size(d) < min(m,n) .or. size(e) < max(0,min(m,n)-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(tauq)) then
        if (size(tauq) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tauq => tauq
    else
        allocate(local_tauq(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(taup)) then
        if (size(taup) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_taup => taup
    else
        allocate(local_taup(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gebrd(m, n, a, lda, d, e, local_tauq, local_taup, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gebrd(m, n, a, lda, d, e, local_tauq, local_taup, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tauq) .and. associated(local_tauq)) &
        deallocate(local_tauq, stat=deallocation_status)
    if (.not. present(taup) .and. associated(local_taup)) &
        deallocate(local_taup, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebrd:f77_gebrd]].
!> See also: [[mfi_gebrd]], [[f77_gebrd]].
!> Reduces a general `m x n` matrix `a` to bidiagonal form:
!> `d` receives the diagonal and `e` the off-diagonal (superdiagonal if
!> m >= n, subdiagonal otherwise; both real for all types), `tauq`/`taup` (optional) the Householder scalars, and `a` is
!> overwritten with the reflectors.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `d`/`e`/`tauq`/`taup`).
pure subroutine mfi_dgebrd(a, d, e, tauq, taup, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: d(:)
    real(REAL64), intent(out) :: e(:)
    real(REAL64), intent(out), optional, target :: tauq(:), taup(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tauq(:), local_taup(:), work(:)
    real(REAL64) :: s_work(1)
    local_tauq => null()
    local_taup => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    if (size(d) < min(m,n) .or. size(e) < max(0,min(m,n)-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(tauq)) then
        if (size(tauq) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tauq => tauq
    else
        allocate(local_tauq(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(taup)) then
        if (size(taup) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_taup => taup
    else
        allocate(local_taup(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gebrd(m, n, a, lda, d, e, local_tauq, local_taup, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gebrd(m, n, a, lda, d, e, local_tauq, local_taup, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tauq) .and. associated(local_tauq)) &
        deallocate(local_tauq, stat=deallocation_status)
    if (.not. present(taup) .and. associated(local_taup)) &
        deallocate(local_taup, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebrd:f77_gebrd]].
!> See also: [[mfi_gebrd]], [[f77_gebrd]].
!> Reduces a general `m x n` matrix `a` to bidiagonal form:
!> `d` receives the diagonal and `e` the off-diagonal (superdiagonal if
!> m >= n, subdiagonal otherwise; both real for all types), `tauq`/`taup` (optional) the Householder scalars, and `a` is
!> overwritten with the reflectors.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `d`/`e`/`tauq`/`taup`).
pure subroutine mfi_cgebrd(a, d, e, tauq, taup, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: d(:)
    real(REAL32), intent(out) :: e(:)
    complex(REAL32), intent(out), optional, target :: tauq(:), taup(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tauq(:), local_taup(:), work(:)
    complex(REAL32) :: s_work(1)
    local_tauq => null()
    local_taup => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    if (size(d) < min(m,n) .or. size(e) < max(0,min(m,n)-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(tauq)) then
        if (size(tauq) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tauq => tauq
    else
        allocate(local_tauq(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(taup)) then
        if (size(taup) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_taup => taup
    else
        allocate(local_taup(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gebrd(m, n, a, lda, d, e, local_tauq, local_taup, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gebrd(m, n, a, lda, d, e, local_tauq, local_taup, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tauq) .and. associated(local_tauq)) &
        deallocate(local_tauq, stat=deallocation_status)
    if (.not. present(taup) .and. associated(local_taup)) &
        deallocate(local_taup, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebrd:f77_gebrd]].
!> See also: [[mfi_gebrd]], [[f77_gebrd]].
!> Reduces a general `m x n` matrix `a` to bidiagonal form:
!> `d` receives the diagonal and `e` the off-diagonal (superdiagonal if
!> m >= n, subdiagonal otherwise; both real for all types), `tauq`/`taup` (optional) the Householder scalars, and `a` is
!> overwritten with the reflectors.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `d`/`e`/`tauq`/`taup`).
pure subroutine mfi_zgebrd(a, d, e, tauq, taup, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: d(:)
    real(REAL64), intent(out) :: e(:)
    complex(REAL64), intent(out), optional, target :: tauq(:), taup(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tauq(:), local_taup(:), work(:)
    complex(REAL64) :: s_work(1)
    local_tauq => null()
    local_taup => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    if (size(d) < min(m,n) .or. size(e) < max(0,min(m,n)-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(tauq)) then
        if (size(tauq) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tauq => tauq
    else
        allocate(local_tauq(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(taup)) then
        if (size(taup) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_taup => taup
    else
        allocate(local_taup(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gebrd(m, n, a, lda, d, e, local_tauq, local_taup, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gebrd(m, n, a, lda, d, e, local_tauq, local_taup, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tauq) .and. associated(local_tauq)) &
        deallocate(local_tauq, stat=deallocation_status)
    if (.not. present(taup) .and. associated(local_taup)) &
        deallocate(local_taup, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebrd', local_info)
    end if
end subroutine
end module

