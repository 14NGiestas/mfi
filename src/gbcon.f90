module f77_lapack_gbcon
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBCON.
!> Supports s, d, c, z.
!> See also: [[mfi_gbcon]], [[sgbcon]], [[dgbcon]], [[cgbcon]], [[zgbcon]].
interface f77_gbcon
!> Original interface for SGBCON
!> See also: [[mfi_gbcon]], [[gbcon]].
!> SGBCON estimates the reciprocal condition number of a general
!> band matrix using the LU factorization from ?gbtrf.
pure subroutine sgbcon(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    real(REAL32), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DGBCON
!> See also: [[mfi_gbcon]], [[gbcon]].
!> DGBCON estimates the reciprocal condition number of a general
!> band matrix using the LU factorization from ?gbtrf.
pure subroutine dgbcon(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    real(REAL64), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CGBCON
!> See also: [[mfi_gbcon]], [[gbcon]].
!> CGBCON estimates the reciprocal condition number of a general
!> band matrix using the LU factorization from ?gbtrf.
pure subroutine cgbcon(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    complex(REAL32), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZGBCON
!> See also: [[mfi_gbcon]], [[gbcon]].
!> ZGBCON estimates the reciprocal condition number of a general
!> band matrix using the LU factorization from ?gbtrf.
pure subroutine zgbcon(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    complex(REAL64), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
end interface
end module

