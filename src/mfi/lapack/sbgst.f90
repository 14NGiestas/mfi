module mfi_lapack_sbgst
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SBGST.
!> Supports s, d.
!> See also:
!> [[f77_sbgst:ssbgst]], [[f77_sbgst:dsbgst]].
interface mfi_sbgst
    module procedure :: mfi_ssbgst
    module procedure :: mfi_dsbgst
end interface

contains

!> Modern interface for [[f77_sbgst:f77_sbgst]].
!> See also: [[mfi_sbgst]], [[f77_sbgst]].
!> Reduces the symmetric/Hermitian positive-definite banded generalized
!> eigenproblem \( A x = \lambda B x \) to standard form \( C y =
!> \lambda y \), where `C` has the same bandwidth as `A`.
!>
!> `ab` is the band storage of `A` with `ka+1` rows (`ka` defaults to
!> `size(ab,1)-1`) and is overwritten by `C`. `bb` holds the split
!> Cholesky factor of `B` with `kb+1` rows (`kb` defaults to
!> `size(bb,1)-1`), as computed by [[mfi_pbstf]]. `x`, when present,
!> receives the `n x n` transformation matrix; `uplo` selects the stored
!> triangle (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`/`ka`/`kb` or short arrays).
pure subroutine mfi_ssbgst(ab, bb, ka, kb, uplo, x, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(in) :: bb(:,:)
    real(REAL32), intent(out), optional, target :: x(:,:)
    integer, intent(in), optional :: ka
    integer :: local_ka
    integer, intent(in), optional :: kb
    integer :: local_kb
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    character :: vect
    integer :: n, lka, lkb, ldab, ldbb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: local_x(:,:)
    real(REAL32), pointer :: work(:)
    real(REAL32), target :: x_dummy(1,1)
    local_x => null()
    work => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    ldbb = max(1,size(bb,1))
    lka = size(ab,1) - 1
    if (present(ka)) lka = ka
    lkb = size(bb,1) - 1
    if (present(kb)) lkb = kb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. lka < 0 .or. lkb < 0 .or. lkb > lka) then
        local_info = -1001
        goto 404
    end if
    if (size(ab,1) < lka+1 .or. size(bb,1) < lkb+1 .or. size(bb,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(x)) then
        if (size(x,1) < max(1,n) .or. size(x,2) < max(1,n)) then
            local_info = -1001
            goto 404
        end if
        vect = 'V'
        ldx = max(1,size(x,1))
        local_x => x
    else
        vect = 'N'
        ldx = 1
        local_x => x_dummy
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_sbgst(vect, local_uplo, n, lka, lkb, ab, ldab, bb, ldbb, local_x, &
                      ldx, work, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sbgst', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sbgst:f77_sbgst]].
!> See also: [[mfi_sbgst]], [[f77_sbgst]].
!> Reduces the symmetric/Hermitian positive-definite banded generalized
!> eigenproblem \( A x = \lambda B x \) to standard form \( C y =
!> \lambda y \), where `C` has the same bandwidth as `A`.
!>
!> `ab` is the band storage of `A` with `ka+1` rows (`ka` defaults to
!> `size(ab,1)-1`) and is overwritten by `C`. `bb` holds the split
!> Cholesky factor of `B` with `kb+1` rows (`kb` defaults to
!> `size(bb,1)-1`), as computed by [[mfi_pbstf]]. `x`, when present,
!> receives the `n x n` transformation matrix; `uplo` selects the stored
!> triangle (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`/`ka`/`kb` or short arrays).
pure subroutine mfi_dsbgst(ab, bb, ka, kb, uplo, x, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(in) :: bb(:,:)
    real(REAL64), intent(out), optional, target :: x(:,:)
    integer, intent(in), optional :: ka
    integer :: local_ka
    integer, intent(in), optional :: kb
    integer :: local_kb
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    character :: vect
    integer :: n, lka, lkb, ldab, ldbb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: local_x(:,:)
    real(REAL64), pointer :: work(:)
    real(REAL64), target :: x_dummy(1,1)
    local_x => null()
    work => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    ldbb = max(1,size(bb,1))
    lka = size(ab,1) - 1
    if (present(ka)) lka = ka
    lkb = size(bb,1) - 1
    if (present(kb)) lkb = kb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. lka < 0 .or. lkb < 0 .or. lkb > lka) then
        local_info = -1001
        goto 404
    end if
    if (size(ab,1) < lka+1 .or. size(bb,1) < lkb+1 .or. size(bb,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(x)) then
        if (size(x,1) < max(1,n) .or. size(x,2) < max(1,n)) then
            local_info = -1001
            goto 404
        end if
        vect = 'V'
        ldx = max(1,size(x,1))
        local_x => x
    else
        vect = 'N'
        ldx = 1
        local_x => x_dummy
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_sbgst(vect, local_uplo, n, lka, lkb, ab, ldab, bb, ldbb, local_x, &
                      ldx, work, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sbgst', local_info)
    end if
end subroutine
end module

