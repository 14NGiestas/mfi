module mfi_lapack_ggglm
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GGGLM.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ggglm:sggglm]], [[f77_ggglm:dggglm]], [[f77_ggglm:cggglm]], [[f77_ggglm:zggglm]].
interface mfi_ggglm
    module procedure :: mfi_sggglm
    module procedure :: mfi_dggglm
    module procedure :: mfi_cggglm
    module procedure :: mfi_zggglm
end interface

contains

!> Modern interface for [[f77_ggglm:f77_ggglm]].
!> See also: [[mfi_ggglm]], [[f77_ggglm]].
!> Solves the general Gauss-Markov linear model
!> minimize \( \| y \|_2 \) subject to \( d = A x + B y \).
pure subroutine mfi_sggglm(a, b, d, x, y, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(out) :: x(:)
    real(REAL32), intent(out) :: y(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    lda = max(1,n)
    ldb = max(1,n)
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggglm', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggglm:f77_ggglm]].
!> See also: [[mfi_ggglm]], [[f77_ggglm]].
!> Solves the general Gauss-Markov linear model
!> minimize \( \| y \|_2 \) subject to \( d = A x + B y \).
pure subroutine mfi_dggglm(a, b, d, x, y, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(out) :: x(:)
    real(REAL64), intent(out) :: y(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    lda = max(1,n)
    ldb = max(1,n)
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggglm', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggglm:f77_ggglm]].
!> See also: [[mfi_ggglm]], [[f77_ggglm]].
!> Solves the general Gauss-Markov linear model
!> minimize \( \| y \|_2 \) subject to \( d = A x + B y \).
pure subroutine mfi_cggglm(a, b, d, x, y, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(out) :: x(:)
    complex(REAL32), intent(out) :: y(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    work => null()
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    lda = max(1,n)
    ldb = max(1,n)
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggglm', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggglm:f77_ggglm]].
!> See also: [[mfi_ggglm]], [[f77_ggglm]].
!> Solves the general Gauss-Markov linear model
!> minimize \( \| y \|_2 \) subject to \( d = A x + B y \).
pure subroutine mfi_zggglm(a, b, d, x, y, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(out) :: x(:)
    complex(REAL64), intent(out) :: y(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    work => null()
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    lda = max(1,n)
    ldb = max(1,n)
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggglm', local_info)
    end if
end subroutine
end module

