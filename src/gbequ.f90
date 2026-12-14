module f77_lapack_gbequ
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBEQU.
!> Supports s, d, c, z.
!> See also: [[mfi_gbequ]], [[sgbequ]], [[dgbequ]], [[cgbequ]], [[zgbequ]].
interface f77_gbequ
!> Original interface for SGBEQU
!> See also: [[mfi_gbequ]], [[gbequ]].
!> SGBEQU computes row and column scaling factors to equilibrate a
!> general band matrix.
pure subroutine sgbequ(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(out) :: r(*)
    real(REAL32), intent(out) :: c(*)
    real(REAL32), intent(out) :: rowcnd
    real(REAL32), intent(out) :: colcnd
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DGBEQU
!> See also: [[mfi_gbequ]], [[gbequ]].
!> DGBEQU computes row and column scaling factors to equilibrate a
!> general band matrix.
pure subroutine dgbequ(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(out) :: r(*)
    real(REAL64), intent(out) :: c(*)
    real(REAL64), intent(out) :: rowcnd
    real(REAL64), intent(out) :: colcnd
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CGBEQU
!> See also: [[mfi_gbequ]], [[gbequ]].
!> CGBEQU computes row and column scaling factors to equilibrate a
!> general band matrix.
pure subroutine cgbequ(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(out) :: r(*)
    real(REAL32), intent(out) :: c(*)
    real(REAL32), intent(out) :: rowcnd
    real(REAL32), intent(out) :: colcnd
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZGBEQU
!> See also: [[mfi_gbequ]], [[gbequ]].
!> ZGBEQU computes row and column scaling factors to equilibrate a
!> general band matrix.
pure subroutine zgbequ(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(out) :: r(*)
    real(REAL64), intent(out) :: c(*)
    real(REAL64), intent(out) :: rowcnd
    real(REAL64), intent(out) :: colcnd
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
end interface
end module

