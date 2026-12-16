module mfi_lapack_ungbr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for UNGBR.
!> Supports c, z.
!> See also:
!> [[f77_ungbr:cungbr]], [[f77_ungbr:zungbr]].
interface mfi_ungbr
    module procedure :: mfi_cungbr
    module procedure :: mfi_zungbr
end interface

contains

!> Modern interface for [[f77_ungbr:f77_ungbr]].
!> See also: [[mfi_ungbr]], [[f77_ungbr]].
!> Generates all or part of the orthogonal/unitary matrix Q or P**T from
!> the elementary reflectors returned by [[mfi_gebrd]].
!>
!> `vect` (optional, `'Q'` default) selects Q (`'Q'`) or P (`'P'`);
!> `a` holds the reflectors as returned by the reduction, `tau` the scalars,
!> and the LAPACK `K` argument is `k` (optional, default `size(tau)`).
!>
!> The legal shapes are LAPACK's: for Q `size(a,2) <= size(a,1)`, for P
!> `size(a,1) <= size(a,2)` (with the array large enough for the result).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `vect`).
pure subroutine mfi_cungbr(a, tau, vect, k, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    character, intent(in), optional :: vect
    character :: local_vect
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, l_k, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    l_k = size(tau)
    if (present(k)) l_k = k
    lda = max(1,m)
    if (present(vect)) then
        local_vect = vect
    else
        local_vect = 'Q'
    end if
    if (index('QqPp', local_vect) == 0) then
        local_info = -1001
        goto 404
    end if
    if (local_vect == 'Q' .or. local_vect == 'q') then
        if (l_k < 0 .or. size(tau) < min(m, l_k)) then
            local_info = -1001
            goto 404
        end if
    else
        if (l_k < 0 .or. size(tau) < min(n, l_k)) then
            local_info = -1001
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ungbr(local_vect, m, n, l_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ungbr(local_vect, m, n, l_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungbr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ungbr:f77_ungbr]].
!> See also: [[mfi_ungbr]], [[f77_ungbr]].
!> Generates all or part of the orthogonal/unitary matrix Q or P**T from
!> the elementary reflectors returned by [[mfi_gebrd]].
!>
!> `vect` (optional, `'Q'` default) selects Q (`'Q'`) or P (`'P'`);
!> `a` holds the reflectors as returned by the reduction, `tau` the scalars,
!> and the LAPACK `K` argument is `k` (optional, default `size(tau)`).
!>
!> The legal shapes are LAPACK's: for Q `size(a,2) <= size(a,1)`, for P
!> `size(a,1) <= size(a,2)` (with the array large enough for the result).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `vect`).
pure subroutine mfi_zungbr(a, tau, vect, k, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    character, intent(in), optional :: vect
    character :: local_vect
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, l_k, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    l_k = size(tau)
    if (present(k)) l_k = k
    lda = max(1,m)
    if (present(vect)) then
        local_vect = vect
    else
        local_vect = 'Q'
    end if
    if (index('QqPp', local_vect) == 0) then
        local_info = -1001
        goto 404
    end if
    if (local_vect == 'Q' .or. local_vect == 'q') then
        if (l_k < 0 .or. size(tau) < min(m, l_k)) then
            local_info = -1001
            goto 404
        end if
    else
        if (l_k < 0 .or. size(tau) < min(n, l_k)) then
            local_info = -1001
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ungbr(local_vect, m, n, l_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ungbr(local_vect, m, n, l_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungbr', local_info)
    end if
end subroutine
end module

