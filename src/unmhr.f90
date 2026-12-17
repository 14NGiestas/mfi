module f77_lapack_unmhr
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNMHR.
!> Supports c, z.
!> See also: [[mfi_unmhr]], [[cunmhr]], [[zunmhr]].
interface f77_unmhr
!> Original interface for CUNMHR
!> See also: [[mfi_unmhr]], [[unmhr]].
!> CUNMHR multiplies a matrix by the orthogonal/unitary Q from
!> the Hessenberg reduction ?gehrd.
pure subroutine cunmhr(side, trans, m, n, ilo, ihi, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: tau(*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZUNMHR
!> See also: [[mfi_unmhr]], [[unmhr]].
!> ZUNMHR multiplies a matrix by the orthogonal/unitary Q from
!> the Hessenberg reduction ?gehrd.
pure subroutine zunmhr(side, trans, m, n, ilo, ihi, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: tau(*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
end interface
end module

