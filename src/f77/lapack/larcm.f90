module f77_lapack_larcm
    use iso_fortran_env
    implicit none

!> Generic old style interface for LARCM.
!> Supports c, z.
!> See also: [[mfi_larcm]], [[clarcm]], [[zlarcm]].
interface f77_larcm
!> Original interface for CLARCM
!> See also: [[mfi_larcm]], [[larcm]].
!> CLARCM performs a real matrix-matrix multiply by a complex matrix.
pure subroutine clarcm(m, n, a, lda, b, ldb, c, ldc, rwork)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldc
    real(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(out) :: c(ldc,*)
    real(REAL32), intent(out) :: rwork(*)
end subroutine
!> Original interface for ZLARCM
!> See also: [[mfi_larcm]], [[larcm]].
!> ZLARCM performs a real matrix-matrix multiply by a complex matrix.
pure subroutine zlarcm(m, n, a, lda, b, ldb, c, ldc, rwork)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldc
    real(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(out) :: c(ldc,*)
    real(REAL64), intent(out) :: rwork(*)
end subroutine
end interface
end module

