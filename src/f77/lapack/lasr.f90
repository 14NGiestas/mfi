module f77_lapack_lasr
    use iso_fortran_env
    implicit none

!> Generic old style interface for LASR.
!> Supports s, d, c, z.
!> See also: [[mfi_lasr]], [[slasr]], [[dlasr]], [[clasr]], [[zlasr]].
interface f77_lasr
!> Original interface for SLASR
!> See also: [[mfi_lasr]], [[lasr]].
!> SLASR applies a sequence of plane rotations to a matrix.
pure subroutine slasr(side, pivot, direct, m, n, c, s, a, lda)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: pivot
    character, intent(in) :: direct
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL32), intent(in) :: c(*)
    real(REAL32), intent(in) :: s(*)
    real(REAL32), intent(inout) :: a(lda,*)
end subroutine
!> Original interface for DLASR
!> See also: [[mfi_lasr]], [[lasr]].
!> DLASR applies a sequence of plane rotations to a matrix.
pure subroutine dlasr(side, pivot, direct, m, n, c, s, a, lda)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: pivot
    character, intent(in) :: direct
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL64), intent(in) :: c(*)
    real(REAL64), intent(in) :: s(*)
    real(REAL64), intent(inout) :: a(lda,*)
end subroutine
!> Original interface for CLASR
!> See also: [[mfi_lasr]], [[lasr]].
!> CLASR applies a sequence of plane rotations to a matrix.
pure subroutine clasr(side, pivot, direct, m, n, c, s, a, lda)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: pivot
    character, intent(in) :: direct
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL32), intent(in) :: c(*)
    real(REAL32), intent(in) :: s(*)
    complex(REAL32), intent(inout) :: a(lda,*)
end subroutine
!> Original interface for ZLASR
!> See also: [[mfi_lasr]], [[lasr]].
!> ZLASR applies a sequence of plane rotations to a matrix.
pure subroutine zlasr(side, pivot, direct, m, n, c, s, a, lda)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: pivot
    character, intent(in) :: direct
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL64), intent(in) :: c(*)
    real(REAL64), intent(in) :: s(*)
    complex(REAL64), intent(inout) :: a(lda,*)
end subroutine
end interface
end module

