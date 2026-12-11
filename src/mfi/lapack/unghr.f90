module mfi_lapack_unghr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for UNGHR.
!> Supports c, z.
!> See also:
!> [[f77_unghr:cunghr]], [[f77_unghr:zunghr]].
interface mfi_unghr
    module procedure :: mfi_cunghr
    module procedure :: mfi_zunghr
end interface

contains

!> Modern interface for [[f77_unghr:f77_unghr]].
!> See also: [[mfi_unghr]], [[f77_unghr]].
!> Generates the orthogonal/unitary matrix Q from the elementary reflectors
!> returned by [[mfi_gehrd]]. `tau` has `max(1,n)-1` elements; `ilo`/`ihi`
!> (optional, default `1`/`n`) must match the ones used in the reduction.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid range or short `tau`).
pure subroutine mfi_cunghr(a, tau, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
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
    if (size(a,1) < n .or. size(tau) < max(1,n)-1) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_unghr(n, local_ilo, local_ihi, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unghr(n, local_ilo, local_ihi, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unghr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unghr:f77_unghr]].
!> See also: [[mfi_unghr]], [[f77_unghr]].
!> Generates the orthogonal/unitary matrix Q from the elementary reflectors
!> returned by [[mfi_gehrd]]. `tau` has `max(1,n)-1` elements; `ilo`/`ihi`
!> (optional, default `1`/`n`) must match the ones used in the reduction.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid range or short `tau`).
pure subroutine mfi_zunghr(a, tau, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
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
    if (size(a,1) < n .or. size(tau) < max(1,n)-1) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_unghr(n, local_ilo, local_ihi, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unghr(n, local_ilo, local_ihi, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unghr', local_info)
    end if
end subroutine
end module

