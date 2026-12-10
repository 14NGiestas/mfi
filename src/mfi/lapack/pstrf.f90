module mfi_lapack_pstrf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PSTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pstrf:spstrf]], [[f77_pstrf:dpstrf]], [[f77_pstrf:cpstrf]], [[f77_pstrf:zpstrf]].
interface mfi_pstrf
    module procedure :: mfi_spstrf
    module procedure :: mfi_dpstrf
    module procedure :: mfi_cpstrf
    module procedure :: mfi_zpstrf
end interface

contains

!> Modern interface for [[f77_pstrf:f77_pstrf]].
!> See also: [[mfi_pstrf]], [[f77_pstrf]].
!> Computes the Cholesky factorization with complete pivoting of a
!> symmetric/Hermitian positive semidefinite matrix:
!> \( P^T A P = U^T U \) (`uplo='U'`) or \( P^T A P = L L^T \) (`uplo='L'`).
!> `rank` returns the rank and `piv` the permutation. `tol < 0` (default)
!> uses \( n \epsilon \max(A_{kk}) \).
!>
!> `info` follows the LAPACK convention: `> 0` means A is rank deficient
!> (with the computed rank) or not positive semidefinite; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_spstrf(a, piv, rank, tol, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: piv(:)
    integer, intent(out), optional :: rank
    integer :: local_rank
    real(REAL32), intent(in), optional :: tol
    real(REAL32) :: local_tol
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    integer, pointer :: local_piv(:)
    real(REAL32), allocatable :: work(:)
    local_piv => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_rank = 0
    if (present(piv)) then
        if (size(piv) < n) then
            local_info = -1001
            goto 404
        end if
        local_piv => piv
    else
        allocate(local_piv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(tol)) then
        local_tol = tol
    else
        local_tol = -1.0_wp
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pstrf(local_uplo, n, a, lda, local_piv, local_rank, local_tol, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    ! LAPACK leaves RANK undefined for N == 0 or on argument errors
    if (n == 0 .or. local_info < 0) local_rank = 0
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(piv) .and. associated(local_piv)) &
        deallocate(local_piv, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pstrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pstrf:f77_pstrf]].
!> See also: [[mfi_pstrf]], [[f77_pstrf]].
!> Computes the Cholesky factorization with complete pivoting of a
!> symmetric/Hermitian positive semidefinite matrix:
!> \( P^T A P = U^T U \) (`uplo='U'`) or \( P^T A P = L L^T \) (`uplo='L'`).
!> `rank` returns the rank and `piv` the permutation. `tol < 0` (default)
!> uses \( n \epsilon \max(A_{kk}) \).
!>
!> `info` follows the LAPACK convention: `> 0` means A is rank deficient
!> (with the computed rank) or not positive semidefinite; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dpstrf(a, piv, rank, tol, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: piv(:)
    integer, intent(out), optional :: rank
    integer :: local_rank
    real(REAL64), intent(in), optional :: tol
    real(REAL64) :: local_tol
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    integer, pointer :: local_piv(:)
    real(REAL64), allocatable :: work(:)
    local_piv => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_rank = 0
    if (present(piv)) then
        if (size(piv) < n) then
            local_info = -1001
            goto 404
        end if
        local_piv => piv
    else
        allocate(local_piv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(tol)) then
        local_tol = tol
    else
        local_tol = -1.0_wp
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pstrf(local_uplo, n, a, lda, local_piv, local_rank, local_tol, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    ! LAPACK leaves RANK undefined for N == 0 or on argument errors
    if (n == 0 .or. local_info < 0) local_rank = 0
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(piv) .and. associated(local_piv)) &
        deallocate(local_piv, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pstrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pstrf:f77_pstrf]].
!> See also: [[mfi_pstrf]], [[f77_pstrf]].
!> Computes the Cholesky factorization with complete pivoting of a
!> symmetric/Hermitian positive semidefinite matrix:
!> \( P^T A P = U^T U \) (`uplo='U'`) or \( P^T A P = L L^T \) (`uplo='L'`).
!> `rank` returns the rank and `piv` the permutation. `tol < 0` (default)
!> uses \( n \epsilon \max(A_{kk}) \).
!>
!> `info` follows the LAPACK convention: `> 0` means A is rank deficient
!> (with the computed rank) or not positive semidefinite; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cpstrf(a, piv, rank, tol, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: piv(:)
    integer, intent(out), optional :: rank
    integer :: local_rank
    real(REAL32), intent(in), optional :: tol
    real(REAL32) :: local_tol
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    integer, pointer :: local_piv(:)
    complex(REAL32), allocatable :: work(:)
    local_piv => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_rank = 0
    if (present(piv)) then
        if (size(piv) < n) then
            local_info = -1001
            goto 404
        end if
        local_piv => piv
    else
        allocate(local_piv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(tol)) then
        local_tol = tol
    else
        local_tol = -1.0_wp
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pstrf(local_uplo, n, a, lda, local_piv, local_rank, local_tol, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    ! LAPACK leaves RANK undefined for N == 0 or on argument errors
    if (n == 0 .or. local_info < 0) local_rank = 0
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(piv) .and. associated(local_piv)) &
        deallocate(local_piv, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pstrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pstrf:f77_pstrf]].
!> See also: [[mfi_pstrf]], [[f77_pstrf]].
!> Computes the Cholesky factorization with complete pivoting of a
!> symmetric/Hermitian positive semidefinite matrix:
!> \( P^T A P = U^T U \) (`uplo='U'`) or \( P^T A P = L L^T \) (`uplo='L'`).
!> `rank` returns the rank and `piv` the permutation. `tol < 0` (default)
!> uses \( n \epsilon \max(A_{kk}) \).
!>
!> `info` follows the LAPACK convention: `> 0` means A is rank deficient
!> (with the computed rank) or not positive semidefinite; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zpstrf(a, piv, rank, tol, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: piv(:)
    integer, intent(out), optional :: rank
    integer :: local_rank
    real(REAL64), intent(in), optional :: tol
    real(REAL64) :: local_tol
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    integer, pointer :: local_piv(:)
    complex(REAL64), allocatable :: work(:)
    local_piv => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_rank = 0
    if (present(piv)) then
        if (size(piv) < n) then
            local_info = -1001
            goto 404
        end if
        local_piv => piv
    else
        allocate(local_piv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(tol)) then
        local_tol = tol
    else
        local_tol = -1.0_wp
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pstrf(local_uplo, n, a, lda, local_piv, local_rank, local_tol, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    ! LAPACK leaves RANK undefined for N == 0 or on argument errors
    if (n == 0 .or. local_info < 0) local_rank = 0
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(piv) .and. associated(local_piv)) &
        deallocate(local_piv, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pstrf', local_info)
    end if
end subroutine
end module

