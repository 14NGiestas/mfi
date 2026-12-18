module mfi_lapack_hpgvd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HPGVD.
!> Supports c, z.
!> See also:
!> [[f77_hpgvd:chpgvd]], [[f77_hpgvd:zhpgvd]].
interface mfi_hpgvd
    module procedure :: mfi_chpgvd
    module procedure :: mfi_zhpgvd
end interface

contains

!> Modern interface for [[f77_hpgvd:f77_hpgvd]].
!> See also: [[mfi_hpgvd]], [[f77_hpgvd]].
!> Computes all eigenvalues and, optionally, eigenvectors of the
!> generalized symmetric/Hermitian-definite eigenproblem
!> \( A x = \lambda B x \) with both matrices in packed storage
!> (`n(n+1)/2` elements each, `n` derived from `ap`), using divide and
!> conquer.
!>
!> `itype` is `1` for \( A x = \lambda B x \) (default), `2` for
!> \( A B x = \lambda x \) and `3` for \( B A x = \lambda x \). `ap` and
!> `bp` are overwritten; `w` receives the eigenvalues in ascending order
!> and `z` (at least `n x n`) the eigenvectors when present. `uplo`
!> selects the packed triangle (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_chpgvd(ap, bp, w, itype, uplo, z, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    complex(REAL32), intent(inout) :: bp(:)
    real(REAL32), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL32), intent(out), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz
    integer :: n, apn, ldz, lwork, liwork, allocation_status, deallocation_status
    integer(int64) :: npack
    integer :: lrwork
    real(REAL32), pointer :: rwork(:)
    complex(REAL32), pointer :: work(:)
    integer,     pointer :: iwork(:)
    complex(REAL32) :: s_work(1), z_dummy(1,1)
    integer :: s_iwork(1)
    real(REAL32) :: s_rwork(1)
    rwork => null()
    work => null()
    iwork => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
        goto 404
    end if
    if (size(bp) < npack .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        jobz = 'V'
        ldz = max(1, size(z,1))
    else
        jobz = 'N'
        ldz = 1
    end if

    ! Retrieve work array sizes
    lwork = -1
    liwork = -1
    lrwork = -1
    call f77_hpgvd(local_itype, jobz, local_uplo, n, ap, bp, w, z_dummy, ldz, &
                      s_work, lwork, s_rwork, lrwork, s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404

    ! LAPACK stores the queried sizes as reals: add a margin so that
    ! single-precision rounding cannot make them one element too short
    lwork = max(1, int(real(s_work(1), wp)) + 16)
    liwork = max(1, s_iwork(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(liwork), stat=allocation_status)
    end if
    lrwork = max(1, int(s_rwork(1)) + 16)
    if (allocation_status == 0) then
        allocate(rwork(lrwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_hpgvd(local_itype, jobz, local_uplo, n, ap, bp, w, z, ldz, &
                              work, lwork, rwork, lrwork, iwork, liwork, local_info)
        else
            call f77_hpgvd(local_itype, jobz, local_uplo, n, ap, bp, w, z_dummy, &
                              ldz, work, lwork, rwork, lrwork, iwork, liwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hpgvd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hpgvd:f77_hpgvd]].
!> See also: [[mfi_hpgvd]], [[f77_hpgvd]].
!> Computes all eigenvalues and, optionally, eigenvectors of the
!> generalized symmetric/Hermitian-definite eigenproblem
!> \( A x = \lambda B x \) with both matrices in packed storage
!> (`n(n+1)/2` elements each, `n` derived from `ap`), using divide and
!> conquer.
!>
!> `itype` is `1` for \( A x = \lambda B x \) (default), `2` for
!> \( A B x = \lambda x \) and `3` for \( B A x = \lambda x \). `ap` and
!> `bp` are overwritten; `w` receives the eigenvalues in ascending order
!> and `z` (at least `n x n`) the eigenvectors when present. `uplo`
!> selects the packed triangle (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zhpgvd(ap, bp, w, itype, uplo, z, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    complex(REAL64), intent(inout) :: bp(:)
    real(REAL64), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL64), intent(out), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz
    integer :: n, apn, ldz, lwork, liwork, allocation_status, deallocation_status
    integer(int64) :: npack
    integer :: lrwork
    real(REAL64), pointer :: rwork(:)
    complex(REAL64), pointer :: work(:)
    integer,     pointer :: iwork(:)
    complex(REAL64) :: s_work(1), z_dummy(1,1)
    integer :: s_iwork(1)
    real(REAL64) :: s_rwork(1)
    rwork => null()
    work => null()
    iwork => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
        goto 404
    end if
    if (size(bp) < npack .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        jobz = 'V'
        ldz = max(1, size(z,1))
    else
        jobz = 'N'
        ldz = 1
    end if

    ! Retrieve work array sizes
    lwork = -1
    liwork = -1
    lrwork = -1
    call f77_hpgvd(local_itype, jobz, local_uplo, n, ap, bp, w, z_dummy, ldz, &
                      s_work, lwork, s_rwork, lrwork, s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404

    ! LAPACK stores the queried sizes as reals: add a margin so that
    ! single-precision rounding cannot make them one element too short
    lwork = max(1, int(real(s_work(1), wp)) + 16)
    liwork = max(1, s_iwork(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(liwork), stat=allocation_status)
    end if
    lrwork = max(1, int(s_rwork(1)) + 16)
    if (allocation_status == 0) then
        allocate(rwork(lrwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_hpgvd(local_itype, jobz, local_uplo, n, ap, bp, w, z, ldz, &
                              work, lwork, rwork, lrwork, iwork, liwork, local_info)
        else
            call f77_hpgvd(local_itype, jobz, local_uplo, n, ap, bp, w, z_dummy, &
                              ldz, work, lwork, rwork, lrwork, iwork, liwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hpgvd', local_info)
    end if
end subroutine
end module

