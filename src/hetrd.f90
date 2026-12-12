module mfi_lapack_hetrd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HETRD.
!> Supports c, z.
!> See also:
!> [[f77_hetrd:chetrd]], [[f77_hetrd:zhetrd]].
interface mfi_hetrd
    module procedure :: mfi_chetrd
    module procedure :: mfi_zhetrd
end interface

contains

!> Modern interface for [[f77_hetrd:f77_hetrd]].
!> See also: [[mfi_hetrd]], [[f77_hetrd]].
!> Reduces a symmetric/Hermitian matrix `a` to tridiagonal form:
!> `d` receives the diagonal, `e` the subdiagonal (real for all types) and
!> `tau` (optional) the Householder scalars. `a` is overwritten with the
!> reflectors.
!>
!> `uplo` selects the stored triangle (default `'U'`).
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `d`/`e`/`tau`).
pure subroutine mfi_chetrd(a, d, e, uplo, tau, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: d(:)
    real(REAL32), intent(out) :: e(:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
    complex(REAL32) :: s_work(1)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(d) < n .or. size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(tau)) then
        if (size(tau) < max(0,n-1)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hetrd(local_uplo, n, a, lda, d, e, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hetrd(local_uplo, n, a, lda, d, e, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hetrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hetrd:f77_hetrd]].
!> See also: [[mfi_hetrd]], [[f77_hetrd]].
!> Reduces a symmetric/Hermitian matrix `a` to tridiagonal form:
!> `d` receives the diagonal, `e` the subdiagonal (real for all types) and
!> `tau` (optional) the Householder scalars. `a` is overwritten with the
!> reflectors.
!>
!> `uplo` selects the stored triangle (default `'U'`).
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (short `d`/`e`/`tau`).
pure subroutine mfi_zhetrd(a, d, e, uplo, tau, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: d(:)
    real(REAL64), intent(out) :: e(:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
    complex(REAL64) :: s_work(1)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(d) < n .or. size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(tau)) then
        if (size(tau) < max(0,n-1)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hetrd(local_uplo, n, a, lda, d, e, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hetrd(local_uplo, n, a, lda, d, e, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hetrd', local_info)
    end if
end subroutine
end module

