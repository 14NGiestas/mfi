module f77_lapack_gbbrd
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBBRD.
!> Supports s, d, c, z.
!> See also: [[mfi_gbbrd]], [[sgbbrd]], [[dgbbrd]], [[cgbbrd]], [[zgbbrd]].
interface f77_gbbrd
!> Original interface for SGBBRD
!> See also: [[mfi_gbbrd]], [[gbbrd]].
!> SGBBRD reduces a general band matrix to bidiagonal form by
!> an orthogonal/unitary similarity transformation.
pure subroutine sgbbrd(vect, m, n, ncc, kl, ku, ab, ldab, d, e, q, ldq, pt, ldpt, c, ldc, &
                         work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: vect
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: d(*)
    real(REAL32), intent(out) :: e(*)
    real(REAL32), intent(out) :: q(ldq,*)
    real(REAL32), intent(out) :: pt(ldpt,*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: ncc
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
    integer, intent(in) :: ldq
    integer, intent(in) :: ldpt
    integer, intent(in) :: ldc
end subroutine
!> Original interface for DGBBRD
!> See also: [[mfi_gbbrd]], [[gbbrd]].
!> DGBBRD reduces a general band matrix to bidiagonal form by
!> an orthogonal/unitary similarity transformation.
pure subroutine dgbbrd(vect, m, n, ncc, kl, ku, ab, ldab, d, e, q, ldq, pt, ldpt, c, ldc, &
                         work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: vect
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: d(*)
    real(REAL64), intent(out) :: e(*)
    real(REAL64), intent(out) :: q(ldq,*)
    real(REAL64), intent(out) :: pt(ldpt,*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: ncc
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
    integer, intent(in) :: ldq
    integer, intent(in) :: ldpt
    integer, intent(in) :: ldc
end subroutine
!> Original interface for CGBBRD
!> See also: [[mfi_gbbrd]], [[gbbrd]].
!> CGBBRD reduces a general band matrix to bidiagonal form by
!> an orthogonal/unitary similarity transformation.
pure subroutine cgbbrd(vect, m, n, ncc, kl, ku, ab, ldab, d, e, q, ldq, pt, ldpt, c, ldc, &
                         work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: vect
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: d(*)
    real(REAL32), intent(out) :: e(*)
    complex(REAL32), intent(out) :: q(ldq,*)
    complex(REAL32), intent(out) :: pt(ldpt,*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: ncc
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
    integer, intent(in) :: ldq
    integer, intent(in) :: ldpt
    integer, intent(in) :: ldc
end subroutine
!> Original interface for ZGBBRD
!> See also: [[mfi_gbbrd]], [[gbbrd]].
!> ZGBBRD reduces a general band matrix to bidiagonal form by
!> an orthogonal/unitary similarity transformation.
pure subroutine zgbbrd(vect, m, n, ncc, kl, ku, ab, ldab, d, e, q, ldq, pt, ldpt, c, ldc, &
                         work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: vect
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: d(*)
    real(REAL64), intent(out) :: e(*)
    complex(REAL64), intent(out) :: q(ldq,*)
    complex(REAL64), intent(out) :: pt(ldpt,*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: ncc
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
    integer, intent(in) :: ldq
    integer, intent(in) :: ldpt
    integer, intent(in) :: ldc
end subroutine
end interface
end module

