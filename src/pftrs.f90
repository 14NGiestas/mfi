module f77_lapack_pftrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for PFTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_pftrs]], [[spftrs]], [[dpftrs]], [[cpftrs]], [[zpftrs]].
interface f77_pftrs
!> Original interface for SPFTRS
!> See also: [[mfi_pftrs]], [[pftrs]].
!> SPFTRS solves a positive definite system in RFP storage using
!> the Cholesky factorization from ?pftrf.
pure subroutine spftrs(transr, uplo, n, nrhs, a, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: a(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPFTRS
!> See also: [[mfi_pftrs]], [[pftrs]].
!> DPFTRS solves a positive definite system in RFP storage using
!> the Cholesky factorization from ?pftrf.
pure subroutine dpftrs(transr, uplo, n, nrhs, a, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: a(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPFTRS
!> See also: [[mfi_pftrs]], [[pftrs]].
!> CPFTRS solves a positive definite system in RFP storage using
!> the Cholesky factorization from ?pftrf.
pure subroutine cpftrs(transr, uplo, n, nrhs, a, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: a(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPFTRS
!> See also: [[mfi_pftrs]], [[pftrs]].
!> ZPFTRS solves a positive definite system in RFP storage using
!> the Cholesky factorization from ?pftrf.
pure subroutine zpftrs(transr, uplo, n, nrhs, a, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: a(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

