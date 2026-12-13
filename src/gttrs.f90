module f77_lapack_gttrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for GTTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_gttrs]], [[sgttrs]], [[dgttrs]], [[cgttrs]], [[zgttrs]].
interface f77_gttrs
!> Original interface for SGTTRS
!> See also: [[mfi_gttrs]], [[gttrs]].
!> SGTTRS solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine sgttrs(trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    real(REAL32), intent(in) :: dl(*)
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: du(*)
    real(REAL32), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DGTTRS
!> See also: [[mfi_gttrs]], [[gttrs]].
!> DGTTRS solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine dgttrs(trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    real(REAL64), intent(in) :: dl(*)
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: du(*)
    real(REAL64), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CGTTRS
!> See also: [[mfi_gttrs]], [[gttrs]].
!> CGTTRS solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine cgttrs(trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    complex(REAL32), intent(in) :: dl(*)
    complex(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: du(*)
    complex(REAL32), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZGTTRS
!> See also: [[mfi_gttrs]], [[gttrs]].
!> ZGTTRS solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine zgttrs(trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    complex(REAL64), intent(in) :: dl(*)
    complex(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: du(*)
    complex(REAL64), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

