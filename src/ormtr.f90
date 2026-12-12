module mfi_lapack_ormtr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for ORMTR.
!> Supports s, d.
!> See also:
!> [[f77_ormtr:sormtr]], [[f77_ormtr:dormtr]].
interface mfi_ormtr
    module procedure :: mfi_sormtr
    module procedure :: mfi_dormtr
end interface

contains

!> Modern interface for [[f77_ormtr:f77_ormtr]].
!> See also: [[mfi_ormtr]], [[f77_ormtr]].
!> Multiplies `c` by the orthogonal/unitary \( Q \) from the tridiagonal
!> reduction [[mfi_sytrd]]/[[mfi_hetrd]]: `side` (`'L'` default) selects
!> \( Q C \) or \( C Q \), `uplo` (`'U'` default) the stored triangle and
!> `trans` (`'N'` default) whether \( Q \) or \( Q^T \) (\( Q^H \) for
!> `'C'`) is applied.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `side`/`uplo`/`trans` or short
!> `tau`).
pure subroutine mfi_sormtr(a, tau, c, side, uplo, trans, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    real(REAL32), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldc, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    lda = max(1,size(a,1))
    ldc = max(1,size(c,1))
    m = size(c,1)
    n = size(c,2)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('LlRr', local_side) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTt', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    ! Q has order m for side='L' and n for side='R', so tau needs m-1/n-1
    if ((local_side == 'L' .or. local_side == 'l')) then
        if (size(tau) < max(0,m-1)) then
            local_info = -1001
            goto 404
        end if
    else
        if (size(tau) < max(0,n-1)) then
            local_info = -1001
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ormtr(local_side, local_uplo, local_trans, m, n, a, lda, tau, c, ldc, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ormtr(local_side, local_uplo, local_trans, m, n, a, lda, tau, c, ldc, &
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
        call mfi_error('f77_ormtr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ormtr:f77_ormtr]].
!> See also: [[mfi_ormtr]], [[f77_ormtr]].
!> Multiplies `c` by the orthogonal/unitary \( Q \) from the tridiagonal
!> reduction [[mfi_sytrd]]/[[mfi_hetrd]]: `side` (`'L'` default) selects
!> \( Q C \) or \( C Q \), `uplo` (`'U'` default) the stored triangle and
!> `trans` (`'N'` default) whether \( Q \) or \( Q^T \) (\( Q^H \) for
!> `'C'`) is applied.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `side`/`uplo`/`trans` or short
!> `tau`).
pure subroutine mfi_dormtr(a, tau, c, side, uplo, trans, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    real(REAL64), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldc, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    lda = max(1,size(a,1))
    ldc = max(1,size(c,1))
    m = size(c,1)
    n = size(c,2)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('LlRr', local_side) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTt', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    ! Q has order m for side='L' and n for side='R', so tau needs m-1/n-1
    if ((local_side == 'L' .or. local_side == 'l')) then
        if (size(tau) < max(0,m-1)) then
            local_info = -1001
            goto 404
        end if
    else
        if (size(tau) < max(0,n-1)) then
            local_info = -1001
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ormtr(local_side, local_uplo, local_trans, m, n, a, lda, tau, c, ldc, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ormtr(local_side, local_uplo, local_trans, m, n, a, lda, tau, c, ldc, &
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
        call mfi_error('f77_ormtr', local_info)
    end if
end subroutine
end module

