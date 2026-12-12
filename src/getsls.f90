module mfi_lapack_getsls
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GETSLS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_getsls:sgetsls]], [[f77_getsls:dgetsls]], [[f77_getsls:cgetsls]], [[f77_getsls:zgetsls]].
interface mfi_getsls
    module procedure :: mfi_sgetsls
    module procedure :: mfi_dgetsls
    module procedure :: mfi_cgetsls
    module procedure :: mfi_zgetsls
end interface

contains

!> Modern interface for [[f77_getsls:f77_getsls]].
!> See also: [[mfi_getsls]], [[f77_getsls]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_sgetsls(a, b, trans, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getsls', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getsls:f77_getsls]].
!> See also: [[mfi_getsls]], [[f77_getsls]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_dgetsls(a, b, trans, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getsls', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getsls:f77_getsls]].
!> See also: [[mfi_getsls]], [[f77_getsls]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_cgetsls(a, b, trans, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getsls', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getsls:f77_getsls]].
!> See also: [[mfi_getsls]], [[f77_getsls]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_zgetsls(a, b, trans, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getsls', local_info)
    end if
end subroutine
end module

