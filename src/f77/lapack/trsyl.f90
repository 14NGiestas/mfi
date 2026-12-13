module f77_lapack_trsyl
    use iso_fortran_env
    implicit none

!> Generic old style interface for TRSYL.
!> Supports s, d, c, z.
!> See also: [[mfi_trsyl]], [[strsyl]], [[dtrsyl]], [[ctrsyl]], [[ztrsyl]].
interface f77_trsyl
!> Original interface for STRSYL
!> See also: [[mfi_trsyl]], [[trsyl]].
!> STRSYL solves a triangular Sylvester equation.
pure subroutine strsyl(trana, tranb, isgn, m, n, a, lda, b, ldb, c, ldc, scale, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trana
    character, intent(in) :: tranb
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: isgn
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldc
end subroutine
!> Original interface for DTRSYL
!> See also: [[mfi_trsyl]], [[trsyl]].
!> DTRSYL solves a triangular Sylvester equation.
pure subroutine dtrsyl(trana, tranb, isgn, m, n, a, lda, b, ldb, c, ldc, scale, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trana
    character, intent(in) :: tranb
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: isgn
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldc
end subroutine
!> Original interface for CTRSYL
!> See also: [[mfi_trsyl]], [[trsyl]].
!> CTRSYL solves a triangular Sylvester equation.
pure subroutine ctrsyl(trana, tranb, isgn, m, n, a, lda, b, ldb, c, ldc, scale, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trana
    character, intent(in) :: tranb
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: isgn
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldc
end subroutine
!> Original interface for ZTRSYL
!> See also: [[mfi_trsyl]], [[trsyl]].
!> ZTRSYL solves a triangular Sylvester equation.
pure subroutine ztrsyl(trana, tranb, isgn, m, n, a, lda, b, ldb, c, ldc, scale, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trana
    character, intent(in) :: tranb
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: isgn
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldc
end subroutine
end interface
end module

