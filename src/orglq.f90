module mfi_lapack_orglq
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for ORGLQ.
!> Supports s, d.
!> See also:
!> [[f77_orglq:sorglq]], [[f77_orglq:dorglq]].
interface mfi_orglq
    module procedure :: mfi_sorglq
    module procedure :: mfi_dorglq
end interface

contains

!> Modern interface for [[f77_orglq:f77_orglq]].
!> See also: [[mfi_orglq]], [[f77_orglq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_sorglq(a, tau, k, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), target  :: s_work(1)
    real(REAL32), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orglq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orglq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orglq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orglq:f77_orglq]].
!> See also: [[mfi_orglq]], [[f77_orglq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_dorglq(a, tau, k, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), target  :: s_work(1)
    real(REAL64), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orglq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orglq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orglq', local_info)
    end if
end subroutine
end module

