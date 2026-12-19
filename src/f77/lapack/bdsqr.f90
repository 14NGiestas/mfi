module f77_lapack_bdsqr
    use iso_fortran_env
    implicit none

!> Generic old style interface for BDSQR.
!> Supports s, d, c, z.
!> See also: [[mfi_bdsqr]], [[sbdsqr]], [[dbdsqr]], [[cbdsqr]], [[zbdsqr]].
interface f77_bdsqr
!> Original interface for SBDSQR
!> See also: [[mfi_bdsqr]], [[bdsqr]].
!> SBDSQR computes the SVD of a bidiagonal matrix, optionally
!> updating matrices of singular vectors (applying \( P^T \), \( P \) or
!> \( Q \) to them).
pure subroutine sbdsqr(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, &
                         ldc, &
                         work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ncvt
    integer, intent(in) :: nru
    integer, intent(in) :: ncc
    integer, intent(in) :: ldvt
    integer, intent(in) :: ldu
    integer, intent(in) :: ldc
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(inout) :: vt(ldvt,*)
    real(REAL32), intent(inout) :: u(ldu,*)
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DBDSQR
!> See also: [[mfi_bdsqr]], [[bdsqr]].
!> DBDSQR computes the SVD of a bidiagonal matrix, optionally
!> updating matrices of singular vectors (applying \( P^T \), \( P \) or
!> \( Q \) to them).
pure subroutine dbdsqr(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, &
                         ldc, &
                         work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ncvt
    integer, intent(in) :: nru
    integer, intent(in) :: ncc
    integer, intent(in) :: ldvt
    integer, intent(in) :: ldu
    integer, intent(in) :: ldc
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(inout) :: vt(ldvt,*)
    real(REAL64), intent(inout) :: u(ldu,*)
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CBDSQR
!> See also: [[mfi_bdsqr]], [[bdsqr]].
!> CBDSQR computes the SVD of a bidiagonal matrix, optionally
!> updating matrices of singular vectors (applying \( P^T \), \( P \) or
!> \( Q \) to them).
pure subroutine cbdsqr(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, &
                         ldc, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ncvt
    integer, intent(in) :: nru
    integer, intent(in) :: ncc
    integer, intent(in) :: ldvt
    integer, intent(in) :: ldu
    integer, intent(in) :: ldc
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    complex(REAL32), intent(inout) :: vt(ldvt,*)
    complex(REAL32), intent(inout) :: u(ldu,*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZBDSQR
!> See also: [[mfi_bdsqr]], [[bdsqr]].
!> ZBDSQR computes the SVD of a bidiagonal matrix, optionally
!> updating matrices of singular vectors (applying \( P^T \), \( P \) or
!> \( Q \) to them).
pure subroutine zbdsqr(uplo, n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, &
                         ldc, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ncvt
    integer, intent(in) :: nru
    integer, intent(in) :: ncc
    integer, intent(in) :: ldvt
    integer, intent(in) :: ldu
    integer, intent(in) :: ldc
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    complex(REAL64), intent(inout) :: vt(ldvt,*)
    complex(REAL64), intent(inout) :: u(ldu,*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

