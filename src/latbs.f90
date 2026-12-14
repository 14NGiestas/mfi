module f77_lapack_latbs
    use iso_fortran_env
    implicit none

!> Generic old style interface for LATBS.
!> Supports s, d, c, z.
!> See also: [[mfi_latbs]], [[slatbs]], [[dlatbs]], [[clatbs]], [[zlatbs]].
interface f77_latbs
!> Original interface for SLATBS
!> See also: [[mfi_latbs]], [[latbs]].
!> SLATBS solves a triangular band system with scaling to prevent
!> overflow.
pure subroutine slatbs(uplo, trans, diag, normin, n, kd, ab, ldab, x, scale, cnorm, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    character, intent(in) :: normin
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(inout) :: x(*)
    real(REAL32), intent(inout) :: cnorm(*)
    real(REAL32), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DLATBS
!> See also: [[mfi_latbs]], [[latbs]].
!> DLATBS solves a triangular band system with scaling to prevent
!> overflow.
pure subroutine dlatbs(uplo, trans, diag, normin, n, kd, ab, ldab, x, scale, cnorm, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    character, intent(in) :: normin
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(inout) :: x(*)
    real(REAL64), intent(inout) :: cnorm(*)
    real(REAL64), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CLATBS
!> See also: [[mfi_latbs]], [[latbs]].
!> CLATBS solves a triangular band system with scaling to prevent
!> overflow.
pure subroutine clatbs(uplo, trans, diag, normin, n, kd, ab, ldab, x, scale, cnorm, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    character, intent(in) :: normin
    complex(REAL32), intent(in) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: x(*)
    real(REAL32), intent(inout) :: cnorm(*)
    real(REAL32), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZLATBS
!> See also: [[mfi_latbs]], [[latbs]].
!> ZLATBS solves a triangular band system with scaling to prevent
!> overflow.
pure subroutine zlatbs(uplo, trans, diag, normin, n, kd, ab, ldab, x, scale, cnorm, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    character, intent(in) :: normin
    complex(REAL64), intent(in) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: x(*)
    real(REAL64), intent(inout) :: cnorm(*)
    real(REAL64), intent(out) :: scale
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
end interface
end module

