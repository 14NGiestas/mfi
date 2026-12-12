module mfi_lapack_sbev
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SBEV.
!> Supports s, d.
!> See also:
!> [[f77_sbev:ssbev]], [[f77_sbev:dsbev]].
interface mfi_sbev
    module procedure :: mfi_ssbev
    module procedure :: mfi_dsbev
end interface

contains

!> Modern interface for [[f77_sbev:f77_sbev]].
!> See also: [[mfi_sbev]], [[f77_sbev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian band matrix.
pure subroutine mfi_ssbev(ab, w, z, jobz, uplo, info)
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(out) :: w(:)
    real(REAL32), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, ldz, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    real(REAL32), pointer :: rwork(:)
    real(REAL32) :: s_z(1,1)
    rwork => null()
    n = size(ab,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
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
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_sbev(local_jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, work, local_info)
    else
        call f77_sbev(local_jobz, local_uplo, n, kd, ab, ldab, w, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_sbev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sbev:f77_sbev]].
!> See also: [[mfi_sbev]], [[f77_sbev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian band matrix.
pure subroutine mfi_dsbev(ab, w, z, jobz, uplo, info)
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(out) :: w(:)
    real(REAL64), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, ldz, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    real(REAL64), pointer :: rwork(:)
    real(REAL64) :: s_z(1,1)
    rwork => null()
    n = size(ab,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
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
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_sbev(local_jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, work, local_info)
    else
        call f77_sbev(local_jobz, local_uplo, n, kd, ab, ldab, w, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_sbev', local_info)
    end if
end subroutine
end module

