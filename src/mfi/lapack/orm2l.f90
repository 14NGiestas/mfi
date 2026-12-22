module mfi_lapack_orm2l
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for ORM2L.
!> Supports s, d.
!> See also:
!> [[f77_orm2l:sorm2l]], [[f77_orm2l:dorm2l]].
interface mfi_orm2l
    module procedure :: mfi_sorm2l
    module procedure :: mfi_dorm2l
end interface

contains

!> Modern interface for [[f77_orm2l:f77_orm2l]].
!> See also: [[mfi_orm2l]], [[f77_orm2l]].
!> Multiplies `c` by the orthogonal/unitary matrix Q from a QL
!> factorization (unblocked form of the `?ormql`/`?unmql` wrappers):
!> \( Q C \) for `side='L'` and \( C Q \) for `side='R'`, or the
!> transposed product when `trans='T'` (real types) or `trans='C'`
!> (complex types, conjugate transpose).
!>
!> `a` holds the `k = size(tau)` reflector columns as returned by
!> `?geqlf` and must have at least `nq` rows (`lda`), where `nq` is
!> `size(c,1)` for `side='L'` and `size(c,2)` for `side='R'`. When
!> `?geqlf` was applied to a matrix with more than `k` columns, the
!> reflectors are in its last `k` columns: pass `a(:, n-k+1:n)`.
!> `side` (default `'L'`) and `trans` (default `'N'`) select the product.
!>
!> `c` is overwritten; `a` is not modified.
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sorm2l(a, tau, c, side, trans, info)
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
    if (k > nq .or. lda < max(1,nq) .or. size(a,2) < k) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,merge(n, m, is_left))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orm2l(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orm2l', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orm2l:f77_orm2l]].
!> See also: [[mfi_orm2l]], [[f77_orm2l]].
!> Multiplies `c` by the orthogonal/unitary matrix Q from a QL
!> factorization (unblocked form of the `?ormql`/`?unmql` wrappers):
!> \( Q C \) for `side='L'` and \( C Q \) for `side='R'`, or the
!> transposed product when `trans='T'` (real types) or `trans='C'`
!> (complex types, conjugate transpose).
!>
!> `a` holds the `k = size(tau)` reflector columns as returned by
!> `?geqlf` and must have at least `nq` rows (`lda`), where `nq` is
!> `size(c,1)` for `side='L'` and `size(c,2)` for `side='R'`. When
!> `?geqlf` was applied to a matrix with more than `k` columns, the
!> reflectors are in its last `k` columns: pass `a(:, n-k+1:n)`.
!> `side` (default `'L'`) and `trans` (default `'N'`) select the product.
!>
!> `c` is overwritten; `a` is not modified.
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dorm2l(a, tau, c, side, trans, info)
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
    if (k > nq .or. lda < max(1,nq) .or. size(a,2) < k) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,merge(n, m, is_left))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orm2l(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orm2l', local_info)
    end if
end subroutine
end module

