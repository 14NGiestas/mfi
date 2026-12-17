module f77_lapack_gbequb
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBEQUB.
!> Supports s, d, c, z.
!> See also: [[mfi_gbequb]], [[sgbequb]], [[dgbequb]], [[cgbequb]], [[zgbequb]].
interface f77_gbequb
!> Original interface for SGBEQUB
!> See also: [[mfi_gbequb]], [[gbequb]].
!> SGBEQUB computes row and column scaling factors to equilibrate a
!> general band matrix.
pure subroutine sgbequb(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info)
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
!> Original interface for DGBEQUB
!> See also: [[mfi_gbequb]], [[gbequb]].
!> DGBEQUB computes row and column scaling factors to equilibrate a
!> general band matrix.
pure subroutine dgbequb(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info)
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
!> Original interface for CGBEQUB
!> See also: [[mfi_gbequb]], [[gbequb]].
!> CGBEQUB computes row and column scaling factors to equilibrate a
!> general band matrix.
pure subroutine cgbequb(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info)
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
!> Original interface for ZGBEQUB
!> See also: [[mfi_gbequb]], [[gbequb]].
!> ZGBEQUB computes row and column scaling factors to equilibrate a
!> general band matrix.
pure subroutine zgbequb(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info)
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

