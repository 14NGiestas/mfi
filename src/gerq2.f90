module mfi_lapack_gerq2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GERQ2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gerq2:sgerq2]], [[f77_gerq2:dgerq2]], [[f77_gerq2:cgerq2]], [[f77_gerq2:zgerq2]].
interface mfi_gerq2
    module procedure :: mfi_sgerq2
    module procedure :: mfi_dgerq2
    module procedure :: mfi_cgerq2
    module procedure :: mfi_zgerq2
end interface

contains

!> Modern interface for [[f77_gerq2:f77_gerq2]].
!> See also: [[mfi_gerq2]], [[f77_gerq2]].
pure subroutine mfi_sgerq2(a, tau, info)
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, m)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerq2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerq2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerq2:f77_gerq2]].
!> See also: [[mfi_gerq2]], [[f77_gerq2]].
pure subroutine mfi_dgerq2(a, tau, info)
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, m)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerq2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerq2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerq2:f77_gerq2]].
!> See also: [[mfi_gerq2]], [[f77_gerq2]].
pure subroutine mfi_cgerq2(a, tau, info)
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, m)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerq2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerq2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerq2:f77_gerq2]].
!> See also: [[mfi_gerq2]], [[f77_gerq2]].
pure subroutine mfi_zgerq2(a, tau, info)
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, m)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerq2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerq2', local_info)
    end if
end subroutine
end module

