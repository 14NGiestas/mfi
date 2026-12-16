module mfi_lapack_ormbr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for ORMBR.
!> Supports s, d.
!> See also:
!> [[f77_ormbr:sormbr]], [[f77_ormbr:dormbr]].
interface mfi_ormbr
    module procedure :: mfi_sormbr
    module procedure :: mfi_dormbr
end interface

contains

!> Modern interface for [[f77_ormbr:f77_ormbr]].
!> See also: [[mfi_ormbr]], [[f77_ormbr]].
!> Multiplies `c` by Q or P (or their transpose) from the bidiagonal reduction
!> [[mfi_gebrd]]: `vect` (`'Q'` default) selects Q or P, `side` (`'L'`
!> default) left or right multiplication, and `trans` (`'N'` default)
!> whether the matrix or its transpose (conjugate transpose for complex
!> `'C'`) is applied.
!>
!> `a` holds the reflectors from the reduction and `tau` the scalars; at
!> most `k` (optional, default `size(tau)`) reflectors are applied (LAPACK
!> uses `min(nq,k)`, `nq` being `m` for `'L'` and `n` for `'R'`).
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1000`
!> (allocation failure) and `-1001` (invalid selector, bad extents or
!> short `tau`).
pure subroutine mfi_sormbr(a, tau, c, vect, side, trans, k, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    real(REAL32), intent(inout) :: c(:,:)
    character, intent(in), optional :: vect
    character :: local_vect
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nq, l_k, kk, lda, ldc, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    m = size(c,1)
    n = size(c,2)
    l_k = size(tau)
    if (present(k)) l_k = k
    lda = max(1,size(a,1))
    ldc = max(1,size(c,1))
    if (present(vect)) then
        local_vect = vect
    else
        local_vect = 'Q'
    end if
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (local_side == 'L' .or. local_side == 'l') then
        nq = m
    else
        nq = n
    end if
    kk = min(nq, l_k)
    if (index('QqPp', local_vect) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTt', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (l_k < 0 .or. size(tau) < kk) then
        local_info = -1001
        goto 404
    end if
    if (local_vect == 'Q' .or. local_vect == 'q') then
        if (((local_side == 'L' .or. local_side == 'l') .and. &
             (size(a,1) < m .or. size(a,2) < kk)) .or. &
            ((local_side == 'R' .or. local_side == 'r') .and. &
             (size(a,1) < n .or. size(a,2) < kk))) then
            local_info = -1001
            goto 404
        end if
    else
        if (((local_side == 'L' .or. local_side == 'l') .and. &
             (size(a,1) < kk .or. size(a,2) < m)) .or. &
            ((local_side == 'R' .or. local_side == 'r') .and. &
             (size(a,1) < kk .or. size(a,2) < n))) then
            local_info = -1001
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ormbr(local_vect, local_side, local_trans, m, n, l_k, a, lda, tau, c, ldc, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ormbr(local_vect, local_side, local_trans, m, n, l_k, a, lda, tau, c, ldc, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ormbr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ormbr:f77_ormbr]].
!> See also: [[mfi_ormbr]], [[f77_ormbr]].
!> Multiplies `c` by Q or P (or their transpose) from the bidiagonal reduction
!> [[mfi_gebrd]]: `vect` (`'Q'` default) selects Q or P, `side` (`'L'`
!> default) left or right multiplication, and `trans` (`'N'` default)
!> whether the matrix or its transpose (conjugate transpose for complex
!> `'C'`) is applied.
!>
!> `a` holds the reflectors from the reduction and `tau` the scalars; at
!> most `k` (optional, default `size(tau)`) reflectors are applied (LAPACK
!> uses `min(nq,k)`, `nq` being `m` for `'L'` and `n` for `'R'`).
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1000`
!> (allocation failure) and `-1001` (invalid selector, bad extents or
!> short `tau`).
pure subroutine mfi_dormbr(a, tau, c, vect, side, trans, k, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    real(REAL64), intent(inout) :: c(:,:)
    character, intent(in), optional :: vect
    character :: local_vect
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nq, l_k, kk, lda, ldc, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    m = size(c,1)
    n = size(c,2)
    l_k = size(tau)
    if (present(k)) l_k = k
    lda = max(1,size(a,1))
    ldc = max(1,size(c,1))
    if (present(vect)) then
        local_vect = vect
    else
        local_vect = 'Q'
    end if
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (local_side == 'L' .or. local_side == 'l') then
        nq = m
    else
        nq = n
    end if
    kk = min(nq, l_k)
    if (index('QqPp', local_vect) == 0 .or. index('LlRr', local_side) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTt', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (l_k < 0 .or. size(tau) < kk) then
        local_info = -1001
        goto 404
    end if
    if (local_vect == 'Q' .or. local_vect == 'q') then
        if (((local_side == 'L' .or. local_side == 'l') .and. &
             (size(a,1) < m .or. size(a,2) < kk)) .or. &
            ((local_side == 'R' .or. local_side == 'r') .and. &
             (size(a,1) < n .or. size(a,2) < kk))) then
            local_info = -1001
            goto 404
        end if
    else
        if (((local_side == 'L' .or. local_side == 'l') .and. &
             (size(a,1) < kk .or. size(a,2) < m)) .or. &
            ((local_side == 'R' .or. local_side == 'r') .and. &
             (size(a,1) < kk .or. size(a,2) < n))) then
            local_info = -1001
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ormbr(local_vect, local_side, local_trans, m, n, l_k, a, lda, tau, c, ldc, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ormbr(local_vect, local_side, local_trans, m, n, l_k, a, lda, tau, c, ldc, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ormbr', local_info)
    end if
end subroutine
end module

