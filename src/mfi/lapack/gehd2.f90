module mfi_lapack_gehd2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEHD2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gehd2:sgehd2]], [[f77_gehd2:dgehd2]], [[f77_gehd2:cgehd2]], [[f77_gehd2:zgehd2]].
interface mfi_gehd2
    module procedure :: mfi_sgehd2
    module procedure :: mfi_dgehd2
    module procedure :: mfi_cgehd2
    module procedure :: mfi_zgehd2
end interface

contains

!> Modern interface for [[f77_gehd2:f77_gehd2]].
!> See also: [[mfi_gehd2]], [[f77_gehd2]].
!> Reduces a general matrix to upper Hessenberg form by orthogonal/unitary
!> similarity transformations (unblocked version of [[mfi_gehrd]]).
!> `tau` (optional) receives the Householder scalars: it writes
!> `tau(ilo:ihi-1)` and leaves the rest untouched (`n-1` elements needed);
!> `ilo`/`ihi` (optional, default `1`/`n`) delimit the active submatrix.
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1001` (invalid
!> `ilo`/`ihi`, `a` with fewer than `n` rows, or short `tau`) and `-1000`
!> (allocation failure).
pure subroutine mfi_sgehd2(a, ilo, ihi, tau, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tau(:), work(:)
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
    allocate(work(n), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gehd2(n, local_ilo, local_ihi, a, lda, local_tau, work, local_info)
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
        call mfi_error('f77_gehd2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gehd2:f77_gehd2]].
!> See also: [[mfi_gehd2]], [[f77_gehd2]].
!> Reduces a general matrix to upper Hessenberg form by orthogonal/unitary
!> similarity transformations (unblocked version of [[mfi_gehrd]]).
!> `tau` (optional) receives the Householder scalars: it writes
!> `tau(ilo:ihi-1)` and leaves the rest untouched (`n-1` elements needed);
!> `ilo`/`ihi` (optional, default `1`/`n`) delimit the active submatrix.
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1001` (invalid
!> `ilo`/`ihi`, `a` with fewer than `n` rows, or short `tau`) and `-1000`
!> (allocation failure).
pure subroutine mfi_dgehd2(a, ilo, ihi, tau, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tau(:), work(:)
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
    allocate(work(n), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gehd2(n, local_ilo, local_ihi, a, lda, local_tau, work, local_info)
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
        call mfi_error('f77_gehd2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gehd2:f77_gehd2]].
!> See also: [[mfi_gehd2]], [[f77_gehd2]].
!> Reduces a general matrix to upper Hessenberg form by orthogonal/unitary
!> similarity transformations (unblocked version of [[mfi_gehrd]]).
!> `tau` (optional) receives the Householder scalars: it writes
!> `tau(ilo:ihi-1)` and leaves the rest untouched (`n-1` elements needed);
!> `ilo`/`ihi` (optional, default `1`/`n`) delimit the active submatrix.
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1001` (invalid
!> `ilo`/`ihi`, `a` with fewer than `n` rows, or short `tau`) and `-1000`
!> (allocation failure).
pure subroutine mfi_cgehd2(a, ilo, ihi, tau, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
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
    allocate(work(n), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gehd2(n, local_ilo, local_ihi, a, lda, local_tau, work, local_info)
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
        call mfi_error('f77_gehd2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gehd2:f77_gehd2]].
!> See also: [[mfi_gehd2]], [[f77_gehd2]].
!> Reduces a general matrix to upper Hessenberg form by orthogonal/unitary
!> similarity transformations (unblocked version of [[mfi_gehrd]]).
!> `tau` (optional) receives the Householder scalars: it writes
!> `tau(ilo:ihi-1)` and leaves the rest untouched (`n-1` elements needed);
!> `ilo`/`ihi` (optional, default `1`/`n`) delimit the active submatrix.
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1001` (invalid
!> `ilo`/`ihi`, `a` with fewer than `n` rows, or short `tau`) and `-1000`
!> (allocation failure).
pure subroutine mfi_zgehd2(a, ilo, ihi, tau, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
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
    allocate(work(n), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gehd2(n, local_ilo, local_ihi, a, lda, local_tau, work, local_info)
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
        call mfi_error('f77_gehd2', local_info)
    end if
end subroutine
end module

