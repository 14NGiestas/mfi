module mfi_lapack_sygvd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYGVD.
!> Supports s, d.
!> See also:
!> [[f77_sygvd:ssygvd]], [[f77_sygvd:dsygvd]].
interface mfi_sygvd
    module procedure :: mfi_ssygvd
    module procedure :: mfi_dsygvd
end interface

contains

!> Modern interface for [[f77_sygvd:f77_sygvd]].
!> See also: [[mfi_sygvd]], [[f77_sygvd]].
!> Computes all eigenvalues and, optionally, eigenvectors of a generalized
!> symmetric/Hermitian definite eigenproblem \( A x = \lambda B x \)
!> (`itype` 1, the default; 2 and 3 as for [[mfi_hegv]]) using divide and
!> conquer.
!>
!> `jobz` (`'N'` default) and `uplo` (`'U'` default) are optional. WORK,
!> IWORK (and RWORK for complex) are sized from LAPACK's query.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `w`/`a`/`b`).
pure subroutine mfi_ssygvd(a, b, w, itype, jobz, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL32),      pointer :: work(:)
    integer,       pointer :: iwork(:)
    real(REAL32) :: s_work(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldb, lwork, liwork, allocation_status, deallocation_status
    work => null()
    iwork => null()
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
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
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    if (size(w) < n .or. size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    lwork = -1
    liwork = -1
    call f77_sygvd(local_itype, local_jobz, local_uplo, n, a, lda, b, ldb, w, &
                      s_work, lwork, s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404
    lwork = max(1, int(real(s_work(1), wp)))
    liwork = max(1, s_iwork(1))
    allocate(work(lwork), iwork(liwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sygvd(local_itype, local_jobz, local_uplo, n, a, lda, b, ldb, w, &
                          work, lwork, iwork, liwork, local_info)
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
        call mfi_error('f77_sygvd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sygvd:f77_sygvd]].
!> See also: [[mfi_sygvd]], [[f77_sygvd]].
!> Computes all eigenvalues and, optionally, eigenvectors of a generalized
!> symmetric/Hermitian definite eigenproblem \( A x = \lambda B x \)
!> (`itype` 1, the default; 2 and 3 as for [[mfi_hegv]]) using divide and
!> conquer.
!>
!> `jobz` (`'N'` default) and `uplo` (`'U'` default) are optional. WORK,
!> IWORK (and RWORK for complex) are sized from LAPACK's query.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `w`/`a`/`b`).
pure subroutine mfi_dsygvd(a, b, w, itype, jobz, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL64),      pointer :: work(:)
    integer,       pointer :: iwork(:)
    real(REAL64) :: s_work(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldb, lwork, liwork, allocation_status, deallocation_status
    work => null()
    iwork => null()
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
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
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    if (size(w) < n .or. size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    lwork = -1
    liwork = -1
    call f77_sygvd(local_itype, local_jobz, local_uplo, n, a, lda, b, ldb, w, &
                      s_work, lwork, s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404
    lwork = max(1, int(real(s_work(1), wp)))
    liwork = max(1, s_iwork(1))
    allocate(work(lwork), iwork(liwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sygvd(local_itype, local_jobz, local_uplo, n, a, lda, b, ldb, w, &
                          work, lwork, iwork, liwork, local_info)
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
        call mfi_error('f77_sygvd', local_info)
    end if
end subroutine
end module

