module mfi_lapack_syev
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYEV.
!> Supports s, d.
!> See also:
!> [[f77_syev:ssyev]], [[f77_syev:dsyev]].
interface mfi_syev
    module procedure :: mfi_ssyev
    module procedure :: mfi_dsyev
end interface

contains

!> Modern interface for [[f77_syev:f77_syev]].
!> See also: [[mfi_syev]], [[f77_syev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix.
pure subroutine mfi_ssyev(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    real(REAL32) :: s_work(1)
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

    ! Retrieve work array size
    lwork = -1
    call f77_syev(local_jobz, local_uplo, n, a, lda, w, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_syev(local_jobz, local_uplo, n, a, lda, w, work, lwork, local_info)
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
        call mfi_error('f77_syev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_syev:f77_syev]].
!> See also: [[mfi_syev]], [[f77_syev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix.
pure subroutine mfi_dsyev(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    real(REAL64) :: s_work(1)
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

    ! Retrieve work array size
    lwork = -1
    call f77_syev(local_jobz, local_uplo, n, a, lda, w, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_syev(local_jobz, local_uplo, n, a, lda, w, work, lwork, local_info)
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
        call mfi_error('f77_syev', local_info)
    end if
end subroutine
end module

