module f77_lapack_unmr3
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNMR3.
!> Supports c, z.
!> See also: [[mfi_unmr3]], [[cunmr3]], [[zunmr3]].
interface f77_unmr3
!> Original interface for CUNMR3
!> See also: [[mfi_unmr3]], [[unmr3]].
!> CUNMR3 multiplies a matrix by the orthogonal/unitary matrix Q
!> from an RZ factorization (unblocked).
pure subroutine cunmr3(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: l
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
end subroutine
!> Original interface for ZUNMR3
!> See also: [[mfi_unmr3]], [[unmr3]].
!> ZUNMR3 multiplies a matrix by the orthogonal/unitary matrix Q
!> from an RZ factorization (unblocked).
pure subroutine zunmr3(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: l
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
end subroutine
end interface
end module

