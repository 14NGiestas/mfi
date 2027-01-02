module mfi_lapack_ppcon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PPCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ppcon:sppcon]], [[f77_ppcon:dppcon]], [[f77_ppcon:cppcon]], [[f77_ppcon:zppcon]].
interface mfi_ppcon
    module procedure :: mfi_sppcon
    module procedure :: mfi_dppcon
    module procedure :: mfi_cppcon
    module procedure :: mfi_zppcon
end interface

contains

!> Modern interface for [[f77_ppcon:f77_ppcon]].
!> See also: [[mfi_ppcon]], [[f77_ppcon]].
!> Estimates the reciprocal of the condition number (1-norm) of a
!> symmetric/Hermitian positive definite matrix in packed storage, using
!> the Cholesky factorization computed by `?pptrf`.
!>
!> `ap` is the packed triangular factor (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `anorm` is the 1-norm of the original
!> matrix. `uplo` (default `'U'`) selects which triangle was factored.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure) or `-1001` (invalid `uplo`).
pure subroutine mfi_sppcon(ap, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ap(:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    integer, pointer :: xwork(:)
    work => null()
    xwork => null()
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if

    allocation_status = 0
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) allocate(xwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ppcon(local_uplo, n, ap, anorm, rcond, work, xwork, local_info)
    else
        local_info = -1000
    end if

    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(xwork)) deallocate(xwork, stat=deallocation_status)

 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppcon:f77_ppcon]].
!> See also: [[mfi_ppcon]], [[f77_ppcon]].
!> Estimates the reciprocal of the condition number (1-norm) of a
!> symmetric/Hermitian positive definite matrix in packed storage, using
!> the Cholesky factorization computed by `?pptrf`.
!>
!> `ap` is the packed triangular factor (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `anorm` is the 1-norm of the original
!> matrix. `uplo` (default `'U'`) selects which triangle was factored.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure) or `-1001` (invalid `uplo`).
pure subroutine mfi_dppcon(ap, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ap(:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    integer, pointer :: xwork(:)
    work => null()
    xwork => null()
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if

    allocation_status = 0
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) allocate(xwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ppcon(local_uplo, n, ap, anorm, rcond, work, xwork, local_info)
    else
        local_info = -1000
    end if

    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(xwork)) deallocate(xwork, stat=deallocation_status)

 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppcon:f77_ppcon]].
!> See also: [[mfi_ppcon]], [[f77_ppcon]].
!> Estimates the reciprocal of the condition number (1-norm) of a
!> symmetric/Hermitian positive definite matrix in packed storage, using
!> the Cholesky factorization computed by `?pptrf`.
!>
!> `ap` is the packed triangular factor (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `anorm` is the 1-norm of the original
!> matrix. `uplo` (default `'U'`) selects which triangle was factored.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure) or `-1001` (invalid `uplo`).
pure subroutine mfi_cppcon(ap, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ap(:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: xwork(:)
    work => null()
    xwork => null()
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if

    allocation_status = 0
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) allocate(xwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ppcon(local_uplo, n, ap, anorm, rcond, work, xwork, local_info)
    else
        local_info = -1000
    end if

    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(xwork)) deallocate(xwork, stat=deallocation_status)

 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppcon:f77_ppcon]].
!> See also: [[mfi_ppcon]], [[f77_ppcon]].
!> Estimates the reciprocal of the condition number (1-norm) of a
!> symmetric/Hermitian positive definite matrix in packed storage, using
!> the Cholesky factorization computed by `?pptrf`.
!>
!> `ap` is the packed triangular factor (length >= `n*(n+1)/2`); `n` is
!> inferred from `size(ap)`. `anorm` is the 1-norm of the original
!> matrix. `uplo` (default `'U'`) selects which triangle was factored.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure) or `-1001` (invalid `uplo`).
pure subroutine mfi_zppcon(ap, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ap(:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, apn, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: xwork(:)
    work => null()
    xwork => null()
    apn = size(ap)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if

    allocation_status = 0
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) allocate(xwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ppcon(local_uplo, n, ap, anorm, rcond, work, xwork, local_info)
    else
        local_info = -1000
    end if

    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(xwork)) deallocate(xwork, stat=deallocation_status)

 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppcon', local_info)
    end if
end subroutine
end module

