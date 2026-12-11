module mfi_lapack_sysv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_sysv:ssysv]], [[f77_sysv:dsysv]], [[f77_sysv:csysv]], [[f77_sysv:zsysv]].
interface mfi_sysv
    module procedure :: mfi_ssysv
    module procedure :: mfi_dsysv
    module procedure :: mfi_csysv
    module procedure :: mfi_zsysv
end interface

contains

!> Modern interface for [[f77_sysv:f77_sysv]].
!> See also: [[mfi_sysv]], [[f77_sysv]].
!> Solves the linear system \( A X = B \) for a symmetric indefinite matrix A.
pure subroutine mfi_ssysv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysv:f77_sysv]].
!> See also: [[mfi_sysv]], [[f77_sysv]].
!> Solves the linear system \( A X = B \) for a symmetric indefinite matrix A.
pure subroutine mfi_dsysv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysv:f77_sysv]].
!> See also: [[mfi_sysv]], [[f77_sysv]].
!> Solves the linear system \( A X = B \) for a symmetric indefinite matrix A.
pure subroutine mfi_csysv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysv:f77_sysv]].
!> See also: [[mfi_sysv]], [[f77_sysv]].
!> Solves the linear system \( A X = B \) for a symmetric indefinite matrix A.
pure subroutine mfi_zsysv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysv', local_info)
    end if
end subroutine
end module

