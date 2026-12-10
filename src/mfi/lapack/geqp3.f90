module mfi_lapack_geqp3
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEQP3.
!> Supports s, d, c, z.
!> See also:
!> [[f77_geqp3:sgeqp3]], [[f77_geqp3:dgeqp3]], [[f77_geqp3:cgeqp3]], [[f77_geqp3:zgeqp3]].
interface mfi_geqp3
    module procedure :: mfi_sgeqp3
    module procedure :: mfi_dgeqp3
    module procedure :: mfi_cgeqp3
    module procedure :: mfi_zgeqp3
end interface

contains

!> Modern interface for [[f77_geqp3:f77_geqp3]].
!> See also: [[mfi_geqp3]], [[f77_geqp3]].
!> Computes a QR factorization with column pivoting:
!> \( A P = Q R \). `jpvt` holds the pivot indices (on entry a nonzero
!> entry pins that column; zero lets LAPACK choose) and `tau` the
!> Householder scalars. Both are optional: `jpvt` is allocated and zeroed
!> when absent, `tau` is allocated internally when absent. On exit `jpvt`
!> contains the permutation such that \( A P = Q R \).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sgeqp3(a, jpvt, tau, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    real(REAL32), pointer :: local_tau(:), work(:)
    real(REAL32) :: s_work(1)
    local_jpvt => null()
    local_tau => null()
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    allocation_status = 0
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

    ! Retrieve work array size
    lwork = -1
    call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqp3', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqp3:f77_geqp3]].
!> See also: [[mfi_geqp3]], [[f77_geqp3]].
!> Computes a QR factorization with column pivoting:
!> \( A P = Q R \). `jpvt` holds the pivot indices (on entry a nonzero
!> entry pins that column; zero lets LAPACK choose) and `tau` the
!> Householder scalars. Both are optional: `jpvt` is allocated and zeroed
!> when absent, `tau` is allocated internally when absent. On exit `jpvt`
!> contains the permutation such that \( A P = Q R \).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dgeqp3(a, jpvt, tau, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    real(REAL64), pointer :: local_tau(:), work(:)
    real(REAL64) :: s_work(1)
    local_jpvt => null()
    local_tau => null()
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    allocation_status = 0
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

    ! Retrieve work array size
    lwork = -1
    call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqp3', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqp3:f77_geqp3]].
!> See also: [[mfi_geqp3]], [[f77_geqp3]].
!> Computes a QR factorization with column pivoting:
!> \( A P = Q R \). `jpvt` holds the pivot indices (on entry a nonzero
!> entry pins that column; zero lets LAPACK choose) and `tau` the
!> Householder scalars. Both are optional: `jpvt` is allocated and zeroed
!> when absent, `tau` is allocated internally when absent. On exit `jpvt`
!> contains the permutation such that \( A P = Q R \).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cgeqp3(a, jpvt, tau, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    complex(REAL32), pointer :: local_tau(:), work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_work(1)
    local_jpvt => null()
    local_tau => null()
    work => null()
    rwork => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    allocation_status = 0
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

    ! Retrieve work array size
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    lwork = -1
    call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqp3', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqp3:f77_geqp3]].
!> See also: [[mfi_geqp3]], [[f77_geqp3]].
!> Computes a QR factorization with column pivoting:
!> \( A P = Q R \). `jpvt` holds the pivot indices (on entry a nonzero
!> entry pins that column; zero lets LAPACK choose) and `tau` the
!> Householder scalars. Both are optional: `jpvt` is allocated and zeroed
!> when absent, `tau` is allocated internally when absent. On exit `jpvt`
!> contains the permutation such that \( A P = Q R \).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zgeqp3(a, jpvt, tau, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    complex(REAL64), pointer :: local_tau(:), work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_work(1)
    local_jpvt => null()
    local_tau => null()
    work => null()
    rwork => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    allocation_status = 0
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

    ! Retrieve work array size
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    lwork = -1
    call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqp3', local_info)
    end if
end subroutine
end module

