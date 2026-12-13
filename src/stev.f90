module mfi_lapack_stev
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for STEV.
!> Supports s, d.
!> See also:
!> [[f77_stev:sstev]], [[f77_stev:dstev]].
interface mfi_stev
    module procedure :: mfi_sstev
    module procedure :: mfi_dstev
end interface

contains

!> Modern interface for [[f77_stev:f77_stev]].
!> See also: [[mfi_stev]], [[f77_stev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix.
pure subroutine mfi_sstev(d, e, z, jobz, info)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL32), allocatable :: work(:)
    real(REAL32) :: s_z(1,1)
    integer :: n, ldz, allocation_status, deallocation_status
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnVv', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (local_jobz == 'V' .or. local_jobz == 'v') then
        allocate(work(max(1,2*n-2)), stat=allocation_status)
    else
        allocate(work(1), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
        call f77_stev(local_jobz, n, d, e, z, ldz, work, local_info)
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
    else
        call f77_stev(local_jobz, n, d, e, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_stev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_stev:f77_stev]].
!> See also: [[mfi_stev]], [[f77_stev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix.
pure subroutine mfi_dstev(d, e, z, jobz, info)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL64), allocatable :: work(:)
    real(REAL64) :: s_z(1,1)
    integer :: n, ldz, allocation_status, deallocation_status
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnVv', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (local_jobz == 'V' .or. local_jobz == 'v') then
        allocate(work(max(1,2*n-2)), stat=allocation_status)
    else
        allocate(work(1), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
        call f77_stev(local_jobz, n, d, e, z, ldz, work, local_info)
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
    else
        call f77_stev(local_jobz, n, d, e, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_stev', local_info)
    end if
end subroutine
end module

