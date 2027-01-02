module f77_lapack_ppcon
    use iso_fortran_env
    implicit none

!> Generic old style interface for PPCON.
!> Supports s, d, c, z.
!> See also: [[mfi_ppcon]], [[sppcon]], [[dppcon]], [[cppcon]], [[zppcon]].
interface f77_ppcon
!> Original interface for SPPCON
!> See also: [[mfi_ppcon]], [[ppcon]].
!> SPPCON estimates the reciprocal of the condition number (in the
!> 1-norm) of a real(REAL32) Hermitian positive definite packed matrix using the
!> Cholesky factorization \( A = U^H U \) or \( A = L L^H \) computed by SPPTRF.
!>
!> An estimate is obtained for norm(inv(A)), and the reciprocal of the
!> condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
pure subroutine sppcon(uplo, n, ap, anorm, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DPPCON
!> See also: [[mfi_ppcon]], [[ppcon]].
!> DPPCON estimates the reciprocal of the condition number (in the
!> 1-norm) of a real(REAL64) Hermitian positive definite packed matrix using the
!> Cholesky factorization \( A = U^H U \) or \( A = L L^H \) computed by DPPTRF.
!>
!> An estimate is obtained for norm(inv(A)), and the reciprocal of the
!> condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
pure subroutine dppcon(uplo, n, ap, anorm, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CPPCON
!> See also: [[mfi_ppcon]], [[ppcon]].
!> CPPCON estimates the reciprocal of the condition number (in the
!> 1-norm) of a complex(REAL32) Hermitian positive definite packed matrix using the
!> Cholesky factorization \( A = U^H U \) or \( A = L L^H \) computed by CPPTRF.
!>
!> An estimate is obtained for norm(inv(A)), and the reciprocal of the
!> condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
pure subroutine cppcon(uplo, n, ap, anorm, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    complex(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPPCON
!> See also: [[mfi_ppcon]], [[ppcon]].
!> ZPPCON estimates the reciprocal of the condition number (in the
!> 1-norm) of a complex(REAL64) Hermitian positive definite packed matrix using the
!> Cholesky factorization \( A = U^H U \) or \( A = L L^H \) computed by ZPPTRF.
!>
!> An estimate is obtained for norm(inv(A)), and the reciprocal of the
!> condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
pure subroutine zppcon(uplo, n, ap, anorm, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    complex(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

