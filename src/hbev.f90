module mfi_lapack_hbev
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HBEV.
!> Supports c, z.
!> See also:
!> [[f77_hbev:chbev]], [[f77_hbev:zhbev]].
interface mfi_hbev
    module procedure :: mfi_chbev
    module procedure :: mfi_zhbev
end interface

contains

!> Modern interface for [[f77_hbev:f77_hbev]].
!> See also: [[mfi_hbev]], [[f77_hbev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian band matrix.
pure subroutine mfi_chbev(ab, w, z, jobz, uplo, info)
    complex(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(out) :: w(:)
    complex(REAL32), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, ldz, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_z(1,1)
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
    if (allocation_status == 0) &
        allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_hbev(local_jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, work, rwork, local_info)
    else
        call f77_hbev(local_jobz, local_uplo, n, kd, ab, ldab, w, s_z, 1, work, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_hbev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hbev:f77_hbev]].
!> See also: [[mfi_hbev]], [[f77_hbev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian band matrix.
pure subroutine mfi_zhbev(ab, w, z, jobz, uplo, info)
    complex(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(out) :: w(:)
    complex(REAL64), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, ldz, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_z(1,1)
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
    if (allocation_status == 0) &
        allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_hbev(local_jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, work, rwork, local_info)
    else
        call f77_hbev(local_jobz, local_uplo, n, kd, ab, ldab, w, s_z, 1, work, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_hbev', local_info)
    end if
end subroutine
end module

