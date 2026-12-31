module f77_lapack_lacrm
    use iso_fortran_env
    implicit none

!> Generic old style interface for LACRM.
!> Supports c, z.
!> See also: [[mfi_lacrm]], [[clacrm]], [[zlacrm]].
interface f77_lacrm
!> Original interface for CLACRM
!> See also: [[mfi_lacrm]], [[lacrm]].
!> CLACRM performs a complex matrix-matrix multiply by a real matrix.
pure subroutine clacrm(m, n, a, lda, b, ldb, c, ldc, rwork)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldc
    complex(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(out) :: c(ldc,*)
    real(REAL32), intent(out) :: rwork(*)
end subroutine
!> Original interface for ZLACRM
!> See also: [[mfi_lacrm]], [[lacrm]].
!> ZLACRM performs a complex matrix-matrix multiply by a real matrix.
pure subroutine zlacrm(m, n, a, lda, b, ldb, c, ldc, rwork)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldc
    complex(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(out) :: c(ldc,*)
    real(REAL64), intent(out) :: rwork(*)
end subroutine
end interface
end module

