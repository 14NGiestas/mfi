module mfi_lapack_sbevd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SBEVD.
!> Supports s, d.
!> See also:
!> [[f77_sbevd:ssbevd]], [[f77_sbevd:dsbevd]].
interface mfi_sbevd
    module procedure :: mfi_ssbevd
    module procedure :: mfi_dsbevd
end interface

contains

!> Modern interface for [[f77_sbevd:f77_sbevd]].
!> See also: [[mfi_sbevd]], [[f77_sbevd]].
!> Computes all eigenvalues and, optionally, eigenvectors of a symmetric
!> (or Hermitian) band matrix stored in the band storage `(kd+1, n)`, with
!> `kd = size(ab,1)-1`, using divide and conquer.
!>
!> `w` receives the eigenvalues in ascending order. `z` (at least `n x n`)
!> returns the eigenvectors when present; `uplo` selects the stored
!> triangle (`'U'` by default). `ab` is overwritten.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_ssbevd(ab, w, uplo, z, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(out) :: w(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL32), intent(out), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz
    integer :: n, kd, ldab, ldz, lwork, liwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    integer,     pointer :: iwork(:)
    real(REAL32) :: s_work(1), z_dummy(1,1)
    integer :: s_iwork(1)
    work => null()
    iwork => null()
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. kd < 0 .or. size(w) < n) then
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
    call f77_sbevd(jobz, local_uplo, n, kd, ab, ldab, w, z_dummy, ldz, &
                      s_work, lwork, s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404

    ! LAPACK stores the queried sizes as reals: add a margin so that
    ! single-precision rounding cannot make them one element too short
    lwork = max(1, int(real(s_work(1), wp)) + 16)
    liwork = max(1, s_iwork(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(liwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_sbevd(jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, &
                              work, lwork, iwork, liwork, local_info)
        else
            call f77_sbevd(jobz, local_uplo, n, kd, ab, ldab, w, z_dummy, ldz, &
                              work, lwork, iwork, liwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sbevd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sbevd:f77_sbevd]].
!> See also: [[mfi_sbevd]], [[f77_sbevd]].
!> Computes all eigenvalues and, optionally, eigenvectors of a symmetric
!> (or Hermitian) band matrix stored in the band storage `(kd+1, n)`, with
!> `kd = size(ab,1)-1`, using divide and conquer.
!>
!> `w` receives the eigenvalues in ascending order. `z` (at least `n x n`)
!> returns the eigenvectors when present; `uplo` selects the stored
!> triangle (`'U'` by default). `ab` is overwritten.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dsbevd(ab, w, uplo, z, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(out) :: w(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL64), intent(out), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz
    integer :: n, kd, ldab, ldz, lwork, liwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    integer,     pointer :: iwork(:)
    real(REAL64) :: s_work(1), z_dummy(1,1)
    integer :: s_iwork(1)
    work => null()
    iwork => null()
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. kd < 0 .or. size(w) < n) then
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
    call f77_sbevd(jobz, local_uplo, n, kd, ab, ldab, w, z_dummy, ldz, &
                      s_work, lwork, s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404

    ! LAPACK stores the queried sizes as reals: add a margin so that
    ! single-precision rounding cannot make them one element too short
    lwork = max(1, int(real(s_work(1), wp)) + 16)
    liwork = max(1, s_iwork(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(liwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_sbevd(jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, &
                              work, lwork, iwork, liwork, local_info)
        else
            call f77_sbevd(jobz, local_uplo, n, kd, ab, ldab, w, z_dummy, ldz, &
                              work, lwork, iwork, liwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sbevd', local_info)
    end if
end subroutine
end module

