module mfi_lapack_gelsy
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GELSY.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gelsy:sgelsy]], [[f77_gelsy:dgelsy]], [[f77_gelsy:cgelsy]], [[f77_gelsy:zgelsy]].
interface mfi_gelsy
    module procedure :: mfi_sgelsy
    module procedure :: mfi_dgelsy
    module procedure :: mfi_cgelsy
    module procedure :: mfi_zgelsy
end interface

contains

!> Modern interface for [[f77_gelsy:f77_gelsy]].
!> See also: [[mfi_gelsy]], [[f77_gelsy]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using a complete orthogonal factorization.
pure subroutine mfi_sgelsy(a, b, jpvt, rcond, rank, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL32), intent(in), optional :: rcond
    real(REAL32) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    real(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    real(REAL32) :: s_work(1)
    local_jpvt => null()
    work => null()
    rwork => null()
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
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = epsilon(1.0_wp)*max(m,n)
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelsy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelsy:f77_gelsy]].
!> See also: [[mfi_gelsy]], [[f77_gelsy]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using a complete orthogonal factorization.
pure subroutine mfi_dgelsy(a, b, jpvt, rcond, rank, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL64), intent(in), optional :: rcond
    real(REAL64) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    real(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    real(REAL64) :: s_work(1)
    local_jpvt => null()
    work => null()
    rwork => null()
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
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = epsilon(1.0_wp)*max(m,n)
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelsy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelsy:f77_gelsy]].
!> See also: [[mfi_gelsy]], [[f77_gelsy]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using a complete orthogonal factorization.
pure subroutine mfi_cgelsy(a, b, jpvt, rcond, rank, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL32), intent(in), optional :: rcond
    real(REAL32) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_work(1)
    local_jpvt => null()
    work => null()
    rwork => null()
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
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = epsilon(1.0_wp)*max(m,n)
    end if
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelsy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelsy:f77_gelsy]].
!> See also: [[mfi_gelsy]], [[f77_gelsy]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using a complete orthogonal factorization.
pure subroutine mfi_zgelsy(a, b, jpvt, rcond, rank, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL64), intent(in), optional :: rcond
    real(REAL64) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_work(1)
    local_jpvt => null()
    work => null()
    rwork => null()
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
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = epsilon(1.0_wp)*max(m,n)
    end if
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelsy', local_info)
    end if
end subroutine
end module

