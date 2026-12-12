module mfi_lapack_orghr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for ORGHR.
!> Supports s, d.
!> See also:
!> [[f77_orghr:sorghr]], [[f77_orghr:dorghr]].
interface mfi_orghr
    module procedure :: mfi_sorghr
    module procedure :: mfi_dorghr
end interface

contains

!> Modern interface for [[f77_orghr:f77_orghr]].
!> See also: [[mfi_orghr]], [[f77_orghr]].
!> Generates the orthogonal/unitary matrix Q from the elementary reflectors
!> returned by [[mfi_gehrd]]. `tau` has `max(1,n)-1` elements; `ilo`/`ihi`
!> (optional, default `1`/`n`) must match the ones used in the reduction.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid range or short `tau`).
pure subroutine mfi_sorghr(a, tau, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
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
    call f77_orghr(n, local_ilo, local_ihi, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orghr(n, local_ilo, local_ihi, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orghr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orghr:f77_orghr]].
!> See also: [[mfi_orghr]], [[f77_orghr]].
!> Generates the orthogonal/unitary matrix Q from the elementary reflectors
!> returned by [[mfi_gehrd]]. `tau` has `max(1,n)-1` elements; `ilo`/`ihi`
!> (optional, default `1`/`n`) must match the ones used in the reduction.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid range or short `tau`).
pure subroutine mfi_dorghr(a, tau, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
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
    call f77_orghr(n, local_ilo, local_ihi, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orghr(n, local_ilo, local_ihi, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orghr', local_info)
    end if
end subroutine
end module

