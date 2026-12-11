module mfi_lapack_gehrd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEHRD.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gehrd:sgehrd]], [[f77_gehrd:dgehrd]], [[f77_gehrd:cgehrd]], [[f77_gehrd:zgehrd]].
interface mfi_gehrd
    module procedure :: mfi_sgehrd
    module procedure :: mfi_dgehrd
    module procedure :: mfi_cgehrd
    module procedure :: mfi_zgehrd
end interface

contains

!> Modern interface for [[f77_gehrd:f77_gehrd]].
!> See also: [[mfi_gehrd]], [[f77_gehrd]].
!> Reduces a general matrix to upper Hessenberg form by orthogonal/unitary
!> similarity transformations. `tau` (optional) receives the Householder
!> scalars and must have `n-1` elements (LAPACK writes `tau(ilo:ihi-1)` and
!> zeroes the rest); `ilo`/`ihi` (optional, default `1`/`n`) delimit the
!> active submatrix (normally from `?gebal`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `ilo`/`ihi`, `a` with fewer
!> than `n` rows, or short `tau`).
pure subroutine mfi_sgehrd(a, ilo, ihi, tau, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tau(:), work(:)
    real(REAL32) :: s_work(1)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if
    if (present(tau)) then
        if (size(tau) < max(1,n)-1) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(max(1,n)-1), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gehrd(n, local_ilo, local_ihi, a, lda, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gehrd(n, local_ilo, local_ihi, a, lda, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gehrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gehrd:f77_gehrd]].
!> See also: [[mfi_gehrd]], [[f77_gehrd]].
!> Reduces a general matrix to upper Hessenberg form by orthogonal/unitary
!> similarity transformations. `tau` (optional) receives the Householder
!> scalars and must have `n-1` elements (LAPACK writes `tau(ilo:ihi-1)` and
!> zeroes the rest); `ilo`/`ihi` (optional, default `1`/`n`) delimit the
!> active submatrix (normally from `?gebal`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `ilo`/`ihi`, `a` with fewer
!> than `n` rows, or short `tau`).
pure subroutine mfi_dgehrd(a, ilo, ihi, tau, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tau(:), work(:)
    real(REAL64) :: s_work(1)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if
    if (present(tau)) then
        if (size(tau) < max(1,n)-1) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(max(1,n)-1), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gehrd(n, local_ilo, local_ihi, a, lda, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gehrd(n, local_ilo, local_ihi, a, lda, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gehrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gehrd:f77_gehrd]].
!> See also: [[mfi_gehrd]], [[f77_gehrd]].
!> Reduces a general matrix to upper Hessenberg form by orthogonal/unitary
!> similarity transformations. `tau` (optional) receives the Householder
!> scalars and must have `n-1` elements (LAPACK writes `tau(ilo:ihi-1)` and
!> zeroes the rest); `ilo`/`ihi` (optional, default `1`/`n`) delimit the
!> active submatrix (normally from `?gebal`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `ilo`/`ihi`, `a` with fewer
!> than `n` rows, or short `tau`).
pure subroutine mfi_cgehrd(a, ilo, ihi, tau, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
    complex(REAL32) :: s_work(1)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if
    if (present(tau)) then
        if (size(tau) < max(1,n)-1) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(max(1,n)-1), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gehrd(n, local_ilo, local_ihi, a, lda, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gehrd(n, local_ilo, local_ihi, a, lda, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gehrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gehrd:f77_gehrd]].
!> See also: [[mfi_gehrd]], [[f77_gehrd]].
!> Reduces a general matrix to upper Hessenberg form by orthogonal/unitary
!> similarity transformations. `tau` (optional) receives the Householder
!> scalars and must have `n-1` elements (LAPACK writes `tau(ilo:ihi-1)` and
!> zeroes the rest); `ilo`/`ihi` (optional, default `1`/`n`) delimit the
!> active submatrix (normally from `?gebal`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `ilo`/`ihi`, `a` with fewer
!> than `n` rows, or short `tau`).
pure subroutine mfi_zgehrd(a, ilo, ihi, tau, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
    complex(REAL64) :: s_work(1)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if
    if (present(tau)) then
        if (size(tau) < max(1,n)-1) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(max(1,n)-1), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gehrd(n, local_ilo, local_ihi, a, lda, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gehrd(n, local_ilo, local_ihi, a, lda, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gehrd', local_info)
    end if
end subroutine
end module

