module mfi_lapack_syevd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYEVD.
!> Supports s, d.
!> See also:
!> [[f77_syevd:ssyevd]], [[f77_syevd:dsyevd]].
interface mfi_syevd
    module procedure :: mfi_ssyevd
    module procedure :: mfi_dsyevd
end interface

contains

!> Modern interface for [[f77_syevd:f77_syevd]].
!> See also: [[mfi_syevd]], [[f77_syevd]].
pure subroutine mfi_ssyevd(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL32),      pointer :: work(:)
    integer,       pointer :: iwork(:)
    real(REAL32)      :: s_work(1)
    integer       :: s_iwork(1)
    integer :: n, lda, lwork, liwork, allocation_status, deallocation_status
    work => null()
    iwork => null()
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
    n   = size(a,2)
    if (size(w) < n .or. size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    lwork  = -1
    liwork = -1

    call f77_syevd(local_jobz,local_uplo,n,a,lda,w, &
                      s_work,lwork,s_iwork,liwork,local_info)
    if (local_info /= 0) goto 404
    lwork  = int(s_work(1))
    liwork = int(s_iwork(1))

    allocate(iwork(liwork), stat=allocation_status)

    if (allocation_status == 0) then
        if (allocation_status == 0) allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_syevd(local_jobz,local_uplo,n,a,lda,w, &
                      work,lwork,iwork,liwork,local_info)
    else
        local_info = -1000
    end if
 404 continue
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(work))  deallocate(work,  stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_syevd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_syevd:f77_syevd]].
!> See also: [[mfi_syevd]], [[f77_syevd]].
pure subroutine mfi_dsyevd(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL64),      pointer :: work(:)
    integer,       pointer :: iwork(:)
    real(REAL64)      :: s_work(1)
    integer       :: s_iwork(1)
    integer :: n, lda, lwork, liwork, allocation_status, deallocation_status
    work => null()
    iwork => null()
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
    n   = size(a,2)
    if (size(w) < n .or. size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    lwork  = -1
    liwork = -1

    call f77_syevd(local_jobz,local_uplo,n,a,lda,w, &
                      s_work,lwork,s_iwork,liwork,local_info)
    if (local_info /= 0) goto 404
    lwork  = int(s_work(1))
    liwork = int(s_iwork(1))

    allocate(iwork(liwork), stat=allocation_status)

    if (allocation_status == 0) then
        if (allocation_status == 0) allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_syevd(local_jobz,local_uplo,n,a,lda,w, &
                      work,lwork,iwork,liwork,local_info)
    else
        local_info = -1000
    end if
 404 continue
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(work))  deallocate(work,  stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_syevd', local_info)
    end if
end subroutine
end module

