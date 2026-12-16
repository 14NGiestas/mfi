module mfi_lapack_unmhr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for UNMHR.
!> Supports c, z.
!> See also:
!> [[f77_unmhr:cunmhr]], [[f77_unmhr:zunmhr]].
interface mfi_unmhr
    module procedure :: mfi_cunmhr
    module procedure :: mfi_zunmhr
end interface

contains

!> Modern interface for [[f77_unmhr:f77_unmhr]].
!> See also: [[mfi_unmhr]], [[f77_unmhr]].
!> Multiplies `c` by the orthogonal/unitary \( Q \) from the Hessenberg
!> reduction [[mfi_gehrd]]: `side` (`'L'` default) selects \( Q C \) or
!> \( C Q \), `trans` (`'N'` default) whether \( Q \), \( Q^T \) (`'T'`,
!> real types only) or \( Q^H \) (`'C'`, complex types only) is applied,
!> and `ilo`/`ihi` (optional, default `1`/`nq` where `nq = m` for `'L'` and
!> `n` for `'R'`) must match the reduction.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid selector, range, `a` extent or
!> short `tau`).
pure subroutine mfi_cunmhr(a, tau, c, side, trans, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    complex(REAL32), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nq, lda, ldc, lwork, allocation_status, deallocation_status
    logical :: is_left
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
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
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    is_left = local_side == 'L' .or. local_side == 'l'
    nq = merge(m, n, is_left)
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = nq
    end if
    if (index('LlRr', local_side) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (lda < max(1,nq) .or. size(a,2) < nq) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,nq) .or. &
        local_ihi < min(local_ilo,nq) .or. local_ihi > nq) then
        local_info = -1001
        goto 404
    end if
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
    call f77_unmhr(local_side, local_trans, m, n, local_ilo, local_ihi, a, lda, tau, c, ldc, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unmhr(local_side, local_trans, m, n, local_ilo, local_ihi, a, lda, tau, c, ldc, &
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
        call mfi_error('f77_unmhr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unmhr:f77_unmhr]].
!> See also: [[mfi_unmhr]], [[f77_unmhr]].
!> Multiplies `c` by the orthogonal/unitary \( Q \) from the Hessenberg
!> reduction [[mfi_gehrd]]: `side` (`'L'` default) selects \( Q C \) or
!> \( C Q \), `trans` (`'N'` default) whether \( Q \), \( Q^T \) (`'T'`,
!> real types only) or \( Q^H \) (`'C'`, complex types only) is applied,
!> and `ilo`/`ihi` (optional, default `1`/`nq` where `nq = m` for `'L'` and
!> `n` for `'R'`) must match the reduction.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid selector, range, `a` extent or
!> short `tau`).
pure subroutine mfi_zunmhr(a, tau, c, side, trans, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    complex(REAL64), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nq, lda, ldc, lwork, allocation_status, deallocation_status
    logical :: is_left
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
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
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    is_left = local_side == 'L' .or. local_side == 'l'
    nq = merge(m, n, is_left)
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = nq
    end if
    if (index('LlRr', local_side) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (lda < max(1,nq) .or. size(a,2) < nq) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,nq) .or. &
        local_ihi < min(local_ilo,nq) .or. local_ihi > nq) then
        local_info = -1001
        goto 404
    end if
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
    call f77_unmhr(local_side, local_trans, m, n, local_ilo, local_ihi, a, lda, tau, c, ldc, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unmhr(local_side, local_trans, m, n, local_ilo, local_ihi, a, lda, tau, c, ldc, &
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
        call mfi_error('f77_unmhr', local_info)
    end if
end subroutine
end module

