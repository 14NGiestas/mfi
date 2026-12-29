module f77_lapack_gtts2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GTTS2.
!> Supports s, d, c, z.
!> See also: [[mfi_gtts2]], [[sgtts2]], [[dgtts2]], [[cgtts2]], [[zgtts2]].
interface f77_gtts2
!> Original interface for SGTTS2
!> See also: [[mfi_gtts2]], [[gtts2]].
!> SGTTS2 solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine sgtts2(itrans, n, nrhs, dl, d, du, du2, ipiv, b, ldb)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: itrans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    real(REAL32), intent(in) :: dl(*)
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: du(*)
    real(REAL32), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: b(ldb,*)
end subroutine
!> Original interface for DGTTS2
!> See also: [[mfi_gtts2]], [[gtts2]].
!> DGTTS2 solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine dgtts2(itrans, n, nrhs, dl, d, du, du2, ipiv, b, ldb)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: itrans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    real(REAL64), intent(in) :: dl(*)
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: du(*)
    real(REAL64), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: b(ldb,*)
end subroutine
!> Original interface for CGTTS2
!> See also: [[mfi_gtts2]], [[gtts2]].
!> CGTTS2 solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine cgtts2(itrans, n, nrhs, dl, d, du, du2, ipiv, b, ldb)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: itrans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    complex(REAL32), intent(in) :: dl(*)
    complex(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: du(*)
    complex(REAL32), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
end subroutine
!> Original interface for ZGTTS2
!> See also: [[mfi_gtts2]], [[gtts2]].
!> ZGTTS2 solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine zgtts2(itrans, n, nrhs, dl, d, du, du2, ipiv, b, ldb)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: itrans
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    complex(REAL64), intent(in) :: dl(*)
    complex(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: du(*)
    complex(REAL64), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
end subroutine
end interface
end module

