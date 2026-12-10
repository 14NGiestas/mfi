module f77_lapack_gbtrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_gbtrf]], [[sgbtrf]], [[dgbtrf]], [[cgbtrf]], [[zgbtrf]].
interface f77_gbtrf
!> Original interface for SGBTRF
!> See also: [[mfi_gbtrf]], [[gbtrf]].
!> SGBTRF computes an LU factorization of a general band matrix.
pure subroutine sgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DGBTRF
!> See also: [[mfi_gbtrf]], [[gbtrf]].
!> DGBTRF computes an LU factorization of a general band matrix.
pure subroutine dgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CGBTRF
!> See also: [[mfi_gbtrf]], [[gbtrf]].
!> CGBTRF computes an LU factorization of a general band matrix.
pure subroutine cgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZGBTRF
!> See also: [[mfi_gbtrf]], [[gbtrf]].
!> ZGBTRF computes an LU factorization of a general band matrix.
pure subroutine zgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
end interface
end module

