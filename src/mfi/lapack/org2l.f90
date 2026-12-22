module mfi_lapack_org2l
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for ORG2L.
!> Supports s, d.
!> See also:
!> [[f77_org2l:sorg2l]], [[f77_org2l:dorg2l]].
interface mfi_org2l
    module procedure :: mfi_sorg2l
    module procedure :: mfi_dorg2l
end interface

contains

!> Modern interface for [[f77_org2l:f77_org2l]].
!> See also: [[mfi_org2l]], [[f77_org2l]].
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
pure subroutine mfi_sorg2l(a, tau, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, k, lda, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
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
        call f77_org2l(m, n, k, a, lda, tau, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_org2l', local_info)
    end if
end subroutine
!> Modern interface for [[f77_org2l:f77_org2l]].
!> See also: [[mfi_org2l]], [[f77_org2l]].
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
pure subroutine mfi_dorg2l(a, tau, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, k, lda, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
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
        call f77_org2l(m, n, k, a, lda, tau, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_org2l', local_info)
    end if
end subroutine
end module

