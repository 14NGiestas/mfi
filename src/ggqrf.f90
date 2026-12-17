module mfi_lapack_ggqrf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GGQRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ggqrf:sggqrf]], [[f77_ggqrf:dggqrf]], [[f77_ggqrf:cggqrf]], [[f77_ggqrf:zggqrf]].
interface mfi_ggqrf
    module procedure :: mfi_sggqrf
    module procedure :: mfi_dggqrf
    module procedure :: mfi_cggqrf
    module procedure :: mfi_zggqrf
end interface

contains

!> Modern interface for [[f77_ggqrf:f77_ggqrf]].
!> See also: [[mfi_ggqrf]], [[f77_ggqrf]].
!> Computes a generalized QR factorization of the `n x m` matrix `a` and
!> the `n x p` matrix `b`: `a = Q R` and `b = Q T` (`Q` of order `n`).
!> `taua` and `taub` (optional) receive the Householder scalars.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `taua`/`taub`).
pure subroutine mfi_sggqrf(a, b, taua, taub, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out), optional, target :: taua(:), taub(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: local_taua(:), local_taub(:), work(:)
    real(REAL32) :: s_work(1)
    local_taua => null()
    local_taub => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    ldb = max(1,size(b,1))
    local_info = 0
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(taua)) then
        if (size(taua) < min(n,m)) then
            local_info = -1001
            goto 404
        end if
        local_taua => taua
    else
        allocate(local_taua(min(n,m)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(taub)) then
        if (size(taub) < min(n,p)) then
            local_info = -1001
            goto 404
        end if
        local_taub => taub
    else
        allocate(local_taub(min(n,p)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggqrf(n, m, p, a, lda, local_taua, b, ldb, local_taub, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggqrf(n, m, p, a, lda, local_taua, b, ldb, local_taub, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(taua) .and. associated(local_taua)) &
        deallocate(local_taua, stat=deallocation_status)
    if (.not. present(taub) .and. associated(local_taub)) &
        deallocate(local_taub, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggqrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggqrf:f77_ggqrf]].
!> See also: [[mfi_ggqrf]], [[f77_ggqrf]].
!> Computes a generalized QR factorization of the `n x m` matrix `a` and
!> the `n x p` matrix `b`: `a = Q R` and `b = Q T` (`Q` of order `n`).
!> `taua` and `taub` (optional) receive the Householder scalars.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `taua`/`taub`).
pure subroutine mfi_dggqrf(a, b, taua, taub, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out), optional, target :: taua(:), taub(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: local_taua(:), local_taub(:), work(:)
    real(REAL64) :: s_work(1)
    local_taua => null()
    local_taub => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    ldb = max(1,size(b,1))
    local_info = 0
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(taua)) then
        if (size(taua) < min(n,m)) then
            local_info = -1001
            goto 404
        end if
        local_taua => taua
    else
        allocate(local_taua(min(n,m)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(taub)) then
        if (size(taub) < min(n,p)) then
            local_info = -1001
            goto 404
        end if
        local_taub => taub
    else
        allocate(local_taub(min(n,p)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggqrf(n, m, p, a, lda, local_taua, b, ldb, local_taub, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggqrf(n, m, p, a, lda, local_taua, b, ldb, local_taub, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(taua) .and. associated(local_taua)) &
        deallocate(local_taua, stat=deallocation_status)
    if (.not. present(taub) .and. associated(local_taub)) &
        deallocate(local_taub, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggqrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggqrf:f77_ggqrf]].
!> See also: [[mfi_ggqrf]], [[f77_ggqrf]].
!> Computes a generalized QR factorization of the `n x m` matrix `a` and
!> the `n x p` matrix `b`: `a = Q R` and `b = Q T` (`Q` of order `n`).
!> `taua` and `taub` (optional) receive the Householder scalars.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `taua`/`taub`).
pure subroutine mfi_cggqrf(a, b, taua, taub, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(out), optional, target :: taua(:), taub(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_taua(:), local_taub(:), work(:)
    complex(REAL32) :: s_work(1)
    local_taua => null()
    local_taub => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    ldb = max(1,size(b,1))
    local_info = 0
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(taua)) then
        if (size(taua) < min(n,m)) then
            local_info = -1001
            goto 404
        end if
        local_taua => taua
    else
        allocate(local_taua(min(n,m)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(taub)) then
        if (size(taub) < min(n,p)) then
            local_info = -1001
            goto 404
        end if
        local_taub => taub
    else
        allocate(local_taub(min(n,p)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggqrf(n, m, p, a, lda, local_taua, b, ldb, local_taub, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggqrf(n, m, p, a, lda, local_taua, b, ldb, local_taub, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(taua) .and. associated(local_taua)) &
        deallocate(local_taua, stat=deallocation_status)
    if (.not. present(taub) .and. associated(local_taub)) &
        deallocate(local_taub, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggqrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggqrf:f77_ggqrf]].
!> See also: [[mfi_ggqrf]], [[f77_ggqrf]].
!> Computes a generalized QR factorization of the `n x m` matrix `a` and
!> the `n x p` matrix `b`: `a = Q R` and `b = Q T` (`Q` of order `n`).
!> `taua` and `taub` (optional) receive the Householder scalars.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `taua`/`taub`).
pure subroutine mfi_zggqrf(a, b, taua, taub, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(out), optional, target :: taua(:), taub(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_taua(:), local_taub(:), work(:)
    complex(REAL64) :: s_work(1)
    local_taua => null()
    local_taub => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    ldb = max(1,size(b,1))
    local_info = 0
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(taua)) then
        if (size(taua) < min(n,m)) then
            local_info = -1001
            goto 404
        end if
        local_taua => taua
    else
        allocate(local_taua(min(n,m)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(taub)) then
        if (size(taub) < min(n,p)) then
            local_info = -1001
            goto 404
        end if
        local_taub => taub
    else
        allocate(local_taub(min(n,p)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggqrf(n, m, p, a, lda, local_taua, b, ldb, local_taub, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggqrf(n, m, p, a, lda, local_taua, b, ldb, local_taub, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(taua) .and. associated(local_taua)) &
        deallocate(local_taua, stat=deallocation_status)
    if (.not. present(taub) .and. associated(local_taub)) &
        deallocate(local_taub, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggqrf', local_info)
    end if
end subroutine
end module

