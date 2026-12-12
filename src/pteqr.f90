module mfi_lapack_pteqr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PTEQR.
!> Supports s, d.
!> See also:
!> [[f77_pteqr:spteqr]], [[f77_pteqr:dpteqr]].
interface mfi_pteqr
    module procedure :: mfi_spteqr
    module procedure :: mfi_dpteqr
end interface

contains

!> Modern interface for [[f77_pteqr:f77_pteqr]].
!> See also: [[mfi_pteqr]], [[f77_pteqr]].
!> Computes all eigenvalues and, optionally, eigenvectors of a positive
!> definite tridiagonal matrix (Cholesky `?pttrf` followed by the
!> bidiagonal SVD `?bdsqr`).
!>
!> When `z` is present it is overwritten with the eigenvectors
!> (`compz='I'`; LAPACK initializes it, so its input content is
!> irrelevant); when absent only the eigenvalues are computed
!> (`compz='N'`). Use the f77 interface for the `compz='V'` accumulation
!> mode.
!>
!> `info`: `1 <= info <= n` means the leading minor of order `info` was not
!> positive definite; `info > n` means the SVD failed to converge (only
!> returned, not raised). MFI's own errors are `-1000` (allocation failure)
!> and `-1001` (short `e`/`z`).
pure subroutine mfi_spteqr(d, e, z, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(inout), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, allocation_status, deallocation_status
    character :: compz
    real(REAL32) :: s_z(1,1)
    real(REAL32), allocatable :: work(:)
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        compz = 'I'
        ldz = max(1,size(z,1))
    else
        compz = 'N'
        ldz = 1
    end if
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
    else if (present(z)) then
        call f77_pteqr(compz, n, d, e, z, ldz, work, local_info)
    else
        call f77_pteqr(compz, n, d, e, s_z, ldz, work, local_info)
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pteqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pteqr:f77_pteqr]].
!> See also: [[mfi_pteqr]], [[f77_pteqr]].
!> Computes all eigenvalues and, optionally, eigenvectors of a positive
!> definite tridiagonal matrix (Cholesky `?pttrf` followed by the
!> bidiagonal SVD `?bdsqr`).
!>
!> When `z` is present it is overwritten with the eigenvectors
!> (`compz='I'`; LAPACK initializes it, so its input content is
!> irrelevant); when absent only the eigenvalues are computed
!> (`compz='N'`). Use the f77 interface for the `compz='V'` accumulation
!> mode.
!>
!> `info`: `1 <= info <= n` means the leading minor of order `info` was not
!> positive definite; `info > n` means the SVD failed to converge (only
!> returned, not raised). MFI's own errors are `-1000` (allocation failure)
!> and `-1001` (short `e`/`z`).
pure subroutine mfi_dpteqr(d, e, z, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(inout), optional :: z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, allocation_status, deallocation_status
    character :: compz
    real(REAL64) :: s_z(1,1)
    real(REAL64), allocatable :: work(:)
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        compz = 'I'
        ldz = max(1,size(z,1))
    else
        compz = 'N'
        ldz = 1
    end if
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
    else if (present(z)) then
        call f77_pteqr(compz, n, d, e, z, ldz, work, local_info)
    else
        call f77_pteqr(compz, n, d, e, s_z, ldz, work, local_info)
    end if
    if (allocated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pteqr', local_info)
    end if
end subroutine
end module

