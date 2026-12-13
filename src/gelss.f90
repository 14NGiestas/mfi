module mfi_lapack_gelss
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GELSS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gelss:sgelss]], [[f77_gelss:dgelss]], [[f77_gelss:cgelss]], [[f77_gelss:zgelss]].
interface mfi_gelss
    module procedure :: mfi_sgelss
    module procedure :: mfi_dgelss
    module procedure :: mfi_cgelss
    module procedure :: mfi_zgelss
end interface

contains

!> Modern interface for [[f77_gelss:f77_gelss]].
!> See also: [[mfi_gelss]], [[f77_gelss]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using the singular value decomposition.
pure subroutine mfi_sgelss(a, b, s, rcond, rank, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out), optional, target :: s(:)
    real(REAL32), intent(in), optional :: rcond
    real(REAL32) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32), pointer :: local_s(:), rwork(:)
    real(REAL32) :: s_work(1)
    work => null()
    rwork => null()
    local_s => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(s)) then
        if (size(s) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = -1.0_wp
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelss', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelss:f77_gelss]].
!> See also: [[mfi_gelss]], [[f77_gelss]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using the singular value decomposition.
pure subroutine mfi_dgelss(a, b, s, rcond, rank, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out), optional, target :: s(:)
    real(REAL64), intent(in), optional :: rcond
    real(REAL64) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64), pointer :: local_s(:), rwork(:)
    real(REAL64) :: s_work(1)
    work => null()
    rwork => null()
    local_s => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(s)) then
        if (size(s) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = -1.0_wp
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelss', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelss:f77_gelss]].
!> See also: [[mfi_gelss]], [[f77_gelss]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using the singular value decomposition.
pure subroutine mfi_cgelss(a, b, s, rcond, rank, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out), optional, target :: s(:)
    real(REAL32), intent(in), optional :: rcond
    real(REAL32) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: local_s(:), rwork(:)
    complex(REAL32) :: s_work(1)
    work => null()
    rwork => null()
    local_s => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(s)) then
        if (size(s) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = -1.0_wp
    end if
    allocate(rwork(max(1,5*min(m,n))), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelss', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelss:f77_gelss]].
!> See also: [[mfi_gelss]], [[f77_gelss]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using the singular value decomposition.
pure subroutine mfi_zgelss(a, b, s, rcond, rank, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out), optional, target :: s(:)
    real(REAL64), intent(in), optional :: rcond
    real(REAL64) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: local_s(:), rwork(:)
    complex(REAL64) :: s_work(1)
    work => null()
    rwork => null()
    local_s => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(s)) then
        if (size(s) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = -1.0_wp
    end if
    allocate(rwork(max(1,5*min(m,n))), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelss', local_info)
    end if
end subroutine
end module

