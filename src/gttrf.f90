module f77_lapack_gttrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for GTTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_gttrf]], [[sgttrf]], [[dgttrf]], [[cgttrf]], [[zgttrf]].
interface f77_gttrf
!> Original interface for SGTTRF
!> See also: [[mfi_gttrf]], [[gttrf]].
!> SGTTRF computes an LU factorization of a general tridiagonal
!> matrix using partial pivoting.
pure subroutine sgttrf(n, dl, d, du, du2, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: dl(*)
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: du(*)
    real(REAL32), intent(out) :: du2(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DGTTRF
!> See also: [[mfi_gttrf]], [[gttrf]].
!> DGTTRF computes an LU factorization of a general tridiagonal
!> matrix using partial pivoting.
pure subroutine dgttrf(n, dl, d, du, du2, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: dl(*)
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: du(*)
    real(REAL64), intent(out) :: du2(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CGTTRF
!> See also: [[mfi_gttrf]], [[gttrf]].
!> CGTTRF computes an LU factorization of a general tridiagonal
!> matrix using partial pivoting.
pure subroutine cgttrf(n, dl, d, du, du2, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: dl(*)
    complex(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(inout) :: du(*)
    complex(REAL32), intent(out) :: du2(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZGTTRF
!> See also: [[mfi_gttrf]], [[gttrf]].
!> ZGTTRF computes an LU factorization of a general tridiagonal
!> matrix using partial pivoting.
pure subroutine zgttrf(n, dl, d, du, du2, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: dl(*)
    complex(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(inout) :: du(*)
    complex(REAL64), intent(out) :: du2(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

