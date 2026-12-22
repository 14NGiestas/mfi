module mfi_lapack_unm2l
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for UNM2L.
!> Supports c, z.
!> See also:
!> [[f77_unm2l:cunm2l]], [[f77_unm2l:zunm2l]].
interface mfi_unm2l
    module procedure :: mfi_cunm2l
    module procedure :: mfi_zunm2l
end interface

contains

!> Modern interface for [[f77_unm2l:f77_unm2l]].
!> See also: [[mfi_unm2l]], [[f77_unm2l]].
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
pure subroutine mfi_cunm2l(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    complex(REAL32), intent(inout) :: c(:,:)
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
    if (index('NnCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (k > nq .or. lda < max(1,nq) .or. size(a,2) < k) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,merge(n, m, is_left))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unm2l(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unm2l', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unm2l:f77_unm2l]].
!> See also: [[mfi_unm2l]], [[f77_unm2l]].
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
pure subroutine mfi_zunm2l(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    complex(REAL64), intent(inout) :: c(:,:)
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
    if (index('NnCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (k > nq .or. lda < max(1,nq) .or. size(a,2) < k) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,merge(n, m, is_left))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unm2l(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unm2l', local_info)
    end if
end subroutine
end module

