module mfi_lapack_gglse
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GGLSE.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gglse:sgglse]], [[f77_gglse:dgglse]], [[f77_gglse:cgglse]], [[f77_gglse:zgglse]].
interface mfi_gglse
    module procedure :: mfi_sgglse
    module procedure :: mfi_dgglse
    module procedure :: mfi_cgglse
    module procedure :: mfi_zgglse
end interface

contains

!> Modern interface for [[f77_gglse:f77_gglse]].
!> See also: [[mfi_gglse]], [[f77_gglse]].
!> Solves the linear equality-constrained least squares problem
!> minimize \( \| c - A x \|_2 \) subject to \( B x = d \).
pure subroutine mfi_sgglse(a, b, c, d, x, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(inout) :: c(:)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(out) :: x(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    p = size(b,1)
    lda = max(1,m)
    ldb = max(1,p)

    ! Retrieve work array size
    lwork = -1
    call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, m + n + p, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gglse', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gglse:f77_gglse]].
!> See also: [[mfi_gglse]], [[f77_gglse]].
!> Solves the linear equality-constrained least squares problem
!> minimize \( \| c - A x \|_2 \) subject to \( B x = d \).
pure subroutine mfi_dgglse(a, b, c, d, x, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(inout) :: c(:)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(out) :: x(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    p = size(b,1)
    lda = max(1,m)
    ldb = max(1,p)

    ! Retrieve work array size
    lwork = -1
    call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, m + n + p, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gglse', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gglse:f77_gglse]].
!> See also: [[mfi_gglse]], [[f77_gglse]].
!> Solves the linear equality-constrained least squares problem
!> minimize \( \| c - A x \|_2 \) subject to \( B x = d \).
pure subroutine mfi_cgglse(a, b, c, d, x, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(inout) :: c(:)
    complex(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(out) :: x(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    p = size(b,1)
    lda = max(1,m)
    ldb = max(1,p)

    ! Retrieve work array size
    lwork = -1
    call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, m + n + p, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gglse', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gglse:f77_gglse]].
!> See also: [[mfi_gglse]], [[f77_gglse]].
!> Solves the linear equality-constrained least squares problem
!> minimize \( \| c - A x \|_2 \) subject to \( B x = d \).
pure subroutine mfi_zgglse(a, b, c, d, x, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(inout) :: c(:)
    complex(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(out) :: x(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    p = size(b,1)
    lda = max(1,m)
    ldb = max(1,p)

    ! Retrieve work array size
    lwork = -1
    call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, m + n + p, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gglse', local_info)
    end if
end subroutine
end module

