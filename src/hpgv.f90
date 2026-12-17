module mfi_lapack_hpgv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HPGV.
!> Supports c, z.
!> See also:
!> [[f77_hpgv:chpgv]], [[f77_hpgv:zhpgv]].
interface mfi_hpgv
    module procedure :: mfi_chpgv
    module procedure :: mfi_zhpgv
end interface

contains

!> Modern interface for [[f77_hpgv:f77_hpgv]].
!> See also: [[mfi_hpgv]], [[f77_hpgv]].
!> Computes eigenvalues and, optionally, eigenvectors of the generalized
!> symmetric/Hermitian definite eigenproblem \( A x = \lambda B x \)
!> (`itype=1`, the default; `2` and `3` for \( A B x = \lambda x \) and
!> \( B A x = \lambda x \)) with both matrices in packed storage.
!>
!> Eigenvectors are computed into `z` when it is present (`jobz='V'`);
!> otherwise only eigenvalues are returned. `uplo` defaults to `'U'`.
!>
!> `n` is derived from `ap` (the largest `n` with `n(n+1)/2 <= size(ap)`),
!> as in LAPACK95.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid selector or short `bp`/`w`/`z`).
pure subroutine mfi_chpgv(ap, bp, w, itype, uplo, z, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    complex(REAL32), intent(inout) :: bp(:)
    real(REAL32), intent(out) :: w(:)
    complex(REAL32), intent(out), optional :: z(:,:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, ldz, lwork, allocation_status, deallocation_status
    character :: local_jobz
    complex(REAL32), allocatable :: work(:)
    complex(REAL32) :: s_z(1,1)
    real(REAL32), allocatable :: rwork(:)
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    local_jobz = 'N'
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(z)) then
        local_jobz = 'V'
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
    else
        ldz = 1
    end if
    if (size(w) < n .or. int(size(bp),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
        goto 404
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
        goto 404
    end if
    lwork = max(1, 3*n)

    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        call f77_hpgv(local_itype, local_jobz, local_uplo, n, ap, bp, w, z, ldz, work, rwork, local_info)
    else
        call f77_hpgv(local_itype, local_jobz, local_uplo, n, ap, bp, w, s_z, 1, work, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hpgv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hpgv:f77_hpgv]].
!> See also: [[mfi_hpgv]], [[f77_hpgv]].
!> Computes eigenvalues and, optionally, eigenvectors of the generalized
!> symmetric/Hermitian definite eigenproblem \( A x = \lambda B x \)
!> (`itype=1`, the default; `2` and `3` for \( A B x = \lambda x \) and
!> \( B A x = \lambda x \)) with both matrices in packed storage.
!>
!> Eigenvectors are computed into `z` when it is present (`jobz='V'`);
!> otherwise only eigenvalues are returned. `uplo` defaults to `'U'`.
!>
!> `n` is derived from `ap` (the largest `n` with `n(n+1)/2 <= size(ap)`),
!> as in LAPACK95.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid selector or short `bp`/`w`/`z`).
pure subroutine mfi_zhpgv(ap, bp, w, itype, uplo, z, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    complex(REAL64), intent(inout) :: bp(:)
    real(REAL64), intent(out) :: w(:)
    complex(REAL64), intent(out), optional :: z(:,:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, ldz, lwork, allocation_status, deallocation_status
    character :: local_jobz
    complex(REAL64), allocatable :: work(:)
    complex(REAL64) :: s_z(1,1)
    real(REAL64), allocatable :: rwork(:)
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    local_jobz = 'N'
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(z)) then
        local_jobz = 'V'
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
    else
        ldz = 1
    end if
    if (size(w) < n .or. int(size(bp),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
        goto 404
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
        goto 404
    end if
    lwork = max(1, 3*n)

    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        call f77_hpgv(local_itype, local_jobz, local_uplo, n, ap, bp, w, z, ldz, work, rwork, local_info)
    else
        call f77_hpgv(local_itype, local_jobz, local_uplo, n, ap, bp, w, s_z, 1, work, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hpgv', local_info)
    end if
end subroutine
end module

