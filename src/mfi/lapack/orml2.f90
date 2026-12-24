module mfi_lapack_orml2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for ORML2.
!> Supports s, d.
!> See also:
!> [[f77_orml2:sorml2]], [[f77_orml2:dorml2]].
interface mfi_orml2
    module procedure :: mfi_sorml2
    module procedure :: mfi_dorml2
end interface

contains

!> Modern interface for [[f77_orml2:f77_orml2]].
!> See also: [[mfi_orml2]], [[f77_orml2]].
!> Multiplies `c` by the orthogonal/unitary matrix Q from an LQ
!> factorization (unblocked form of the `?ormlq`/`?unmlq` wrappers):
!> \( Q C \) for `side='L'` and \( C Q \) for `side='R'`, or the
!> transposed product when `trans='T'` (real types) or `trans='C'`
!> (complex types, conjugate transpose).
!>
!> `a` holds the `k = size(tau)` reflector rows in its first `k` rows as
!> returned by `?gelq2`/`?gelqf`, and must have at least `nq` columns,
!> where `nq` is `size(c,1)` for `side='L'` and `size(c,2)` for `side='R'`.
!> `side` (default `'L'`) and `trans` (default `'N'`) select the product.
!>
!> `c` is overwritten; `a` is not modified on exit (LAPACK writes and
!> restores it). `info` follows the LAPACK convention (negative: invalid
!> argument); MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument).
pure subroutine mfi_sorml2(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    real(REAL32), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, k, nq, lda, ldc, allocation_status, deallocation_status
    logical :: is_left
    real(REAL32), pointer :: work(:)
    work => null()
    m = size(c,1)
    n = size(c,2)
    k = size(tau)
    lda = max(1,size(a,1))
    ldc = max(1,m)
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
    if (index('NnTt', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (k > nq .or. lda < max(1,k) .or. size(a,2) < nq) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,merge(n, m, is_left))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orml2(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orml2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orml2:f77_orml2]].
!> See also: [[mfi_orml2]], [[f77_orml2]].
!> Multiplies `c` by the orthogonal/unitary matrix Q from an LQ
!> factorization (unblocked form of the `?ormlq`/`?unmlq` wrappers):
!> \( Q C \) for `side='L'` and \( C Q \) for `side='R'`, or the
!> transposed product when `trans='T'` (real types) or `trans='C'`
!> (complex types, conjugate transpose).
!>
!> `a` holds the `k = size(tau)` reflector rows in its first `k` rows as
!> returned by `?gelq2`/`?gelqf`, and must have at least `nq` columns,
!> where `nq` is `size(c,1)` for `side='L'` and `size(c,2)` for `side='R'`.
!> `side` (default `'L'`) and `trans` (default `'N'`) select the product.
!>
!> `c` is overwritten; `a` is not modified on exit (LAPACK writes and
!> restores it). `info` follows the LAPACK convention (negative: invalid
!> argument); MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument).
pure subroutine mfi_dorml2(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    real(REAL64), intent(inout) :: c(:,:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, k, nq, lda, ldc, allocation_status, deallocation_status
    logical :: is_left
    real(REAL64), pointer :: work(:)
    work => null()
    m = size(c,1)
    n = size(c,2)
    k = size(tau)
    lda = max(1,size(a,1))
    ldc = max(1,m)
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
    if (index('NnTt', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (k > nq .or. lda < max(1,k) .or. size(a,2) < nq) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,merge(n, m, is_left))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orml2(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orml2', local_info)
    end if
end subroutine
end module

