module mfi_lapack_ung2l
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for UNG2L.
!> Supports c, z.
!> See also:
!> [[f77_ung2l:cung2l]], [[f77_ung2l:zung2l]].
interface mfi_ung2l
    module procedure :: mfi_cung2l
    module procedure :: mfi_zung2l
end interface

contains

!> Modern interface for [[f77_ung2l:f77_ung2l]].
!> See also: [[mfi_ung2l]], [[f77_ung2l]].
!> Generates the last `n` columns of the orthogonal/unitary matrix Q
!> from a QL factorization (as returned by `mfi_geqlf`): on entry `a` holds
!> the reflectors and `tau` (`k = size(tau)`) their factors; on exit `a`
!> holds Q. `k <= n <= m`.
!>
!> Unblocked form of the `?orgql`/`?ungql` wrappers.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cung2l(a, tau, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, k, lda, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    work => null()
    m = size(a,1)
    n = size(a,2)
    k = size(tau)
    lda = max(1,m)
    if (k > n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ung2l(m, n, k, a, lda, tau, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ung2l', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ung2l:f77_ung2l]].
!> See also: [[mfi_ung2l]], [[f77_ung2l]].
!> Generates the last `n` columns of the orthogonal/unitary matrix Q
!> from a QL factorization (as returned by `mfi_geqlf`): on entry `a` holds
!> the reflectors and `tau` (`k = size(tau)`) their factors; on exit `a`
!> holds Q. `k <= n <= m`.
!>
!> Unblocked form of the `?orgql`/`?ungql` wrappers.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zung2l(a, tau, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, k, lda, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    work => null()
    m = size(a,1)
    n = size(a,2)
    k = size(tau)
    lda = max(1,m)
    if (k > n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ung2l(m, n, k, a, lda, tau, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ung2l', local_info)
    end if
end subroutine
end module

