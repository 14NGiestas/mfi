module mfi_lapack_heev
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HEEV.
!> Supports c, z.
!> See also:
!> [[f77_heev:cheev]], [[f77_heev:zheev]].
interface mfi_heev
    module procedure :: mfi_cheev
    module procedure :: mfi_zheev
end interface

contains

!> Modern interface for [[f77_heev:f77_heev]].
!> See also: [[mfi_heev]], [[f77_heev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix.
pure subroutine mfi_cheev(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_work(1)
    work => null()
    rwork => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_heev(local_jobz, local_uplo, n, a, lda, w, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_heev(local_jobz, local_uplo, n, a, lda, w, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_heev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heev:f77_heev]].
!> See also: [[mfi_heev]], [[f77_heev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix.
pure subroutine mfi_zheev(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_work(1)
    work => null()
    rwork => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_heev(local_jobz, local_uplo, n, a, lda, w, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_heev(local_jobz, local_uplo, n, a, lda, w, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_heev', local_info)
    end if
end subroutine
end module

