module f77_lapack_gbtf2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBTF2.
!> Supports s, d, c, z.
!> See also: [[mfi_gbtf2]], [[sgbtf2]], [[dgbtf2]], [[cgbtf2]], [[zgbtf2]].
interface f77_gbtf2
!> Original interface for SGBTF2
!> See also: [[mfi_gbtf2]], [[gbtf2]].
!> SGBTF2 computes an LU factorization of a general band matrix.
pure subroutine sgbtf2(m, n, kl, ku, ab, ldab, ipiv, info)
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
!> Original interface for DGBTF2
!> See also: [[mfi_gbtf2]], [[gbtf2]].
!> DGBTF2 computes an LU factorization of a general band matrix.
pure subroutine dgbtf2(m, n, kl, ku, ab, ldab, ipiv, info)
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
!> Original interface for CGBTF2
!> See also: [[mfi_gbtf2]], [[gbtf2]].
!> CGBTF2 computes an LU factorization of a general band matrix.
pure subroutine cgbtf2(m, n, kl, ku, ab, ldab, ipiv, info)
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
!> Original interface for ZGBTF2
!> See also: [[mfi_gbtf2]], [[gbtf2]].
!> ZGBTF2 computes an LU factorization of a general band matrix.
pure subroutine zgbtf2(m, n, kl, ku, ab, ldab, ipiv, info)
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

