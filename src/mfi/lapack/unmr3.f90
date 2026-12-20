module mfi_lapack_unmr3
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for UNMR3.
!> Supports c, z.
!> See also:
!> [[f77_unmr3:cunmr3]], [[f77_unmr3:zunmr3]].
interface mfi_unmr3
    module procedure :: mfi_cunmr3
    module procedure :: mfi_zunmr3
end interface

contains

!> Modern interface for [[f77_unmr3:f77_unmr3]].
!> See also: [[mfi_unmr3]], [[f77_unmr3]].
!> Multiplies `c` by the orthogonal/unitary matrix Q from the RZ
!> factorization returned by `?tzrzf` (unblocked form of `mfi_ormrz`):
!> \( Q C \) for `side='L'` and \( C Q \) for `side='R'`, or the
!> transposed product when `trans='T'` (real types) or `trans='C'`
!> (complex types, conjugate transpose).
!>
!> `a` and `tau` hold the reflectors as returned by `?tzrzf`; `l` is the
!> number of columns of `a` that contain the meaningful part of them.
!> `side` (default `'L'`) and `trans` (default `'N'`) select the product.
!> `a` needs at least `size(tau)` rows and, when reflectors are applied,
!> `nq` columns, where `nq` is `size(c,1)` for `side='L'` and
!> `size(c,2)` for `side='R'`.
!>
!> `c` is overwritten; `a` is modified by LAPACK but restored on exit.
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cunmr3(a, tau, c, l, side, trans, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: c(:,:)
    complex(REAL32), intent(in) :: tau(:)
    integer, intent(in) :: l
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, k, nq, lda, ldc, allocation_status, deallocation_status
    logical :: is_left
    complex(REAL32), pointer :: work(:)
    work => null()
    m = size(c,1)
    n = size(c,2)
    k = size(tau)
    lda = max(1,size(a,1))
    ldc = max(1,size(c,1))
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
    if (index('LlRr', local_side) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (l < 0 .or. k > nq .or. l > nq .or. size(a,1) < k) then
        local_info = -1001
        goto 404
    end if
    if (k > 0 .and. l > 0 .and. size(a,2) < nq) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,merge(n, m, is_left))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unmr3(local_side, local_trans, m, n, k, l, a, lda, tau, c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unmr3', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unmr3:f77_unmr3]].
!> See also: [[mfi_unmr3]], [[f77_unmr3]].
!> Multiplies `c` by the orthogonal/unitary matrix Q from the RZ
!> factorization returned by `?tzrzf` (unblocked form of `mfi_ormrz`):
!> \( Q C \) for `side='L'` and \( C Q \) for `side='R'`, or the
!> transposed product when `trans='T'` (real types) or `trans='C'`
!> (complex types, conjugate transpose).
!>
!> `a` and `tau` hold the reflectors as returned by `?tzrzf`; `l` is the
!> number of columns of `a` that contain the meaningful part of them.
!> `side` (default `'L'`) and `trans` (default `'N'`) select the product.
!> `a` needs at least `size(tau)` rows and, when reflectors are applied,
!> `nq` columns, where `nq` is `size(c,1)` for `side='L'` and
!> `size(c,2)` for `side='R'`.
!>
!> `c` is overwritten; `a` is modified by LAPACK but restored on exit.
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zunmr3(a, tau, c, l, side, trans, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: c(:,:)
    complex(REAL64), intent(in) :: tau(:)
    integer, intent(in) :: l
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, k, nq, lda, ldc, allocation_status, deallocation_status
    logical :: is_left
    complex(REAL64), pointer :: work(:)
    work => null()
    m = size(c,1)
    n = size(c,2)
    k = size(tau)
    lda = max(1,size(a,1))
    ldc = max(1,size(c,1))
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
    if (index('LlRr', local_side) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (l < 0 .or. k > nq .or. l > nq .or. size(a,1) < k) then
        local_info = -1001
        goto 404
    end if
    if (k > 0 .and. l > 0 .and. size(a,2) < nq) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,merge(n, m, is_left))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unmr3(local_side, local_trans, m, n, k, l, a, lda, tau, c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unmr3', local_info)
    end if
end subroutine
end module

