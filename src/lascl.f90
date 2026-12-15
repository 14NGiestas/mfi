module f77_lapack_lascl
    use iso_fortran_env
    implicit none

!> Generic old style interface for LASCL.
!> Supports s, d, c, z.
!> See also: [[mfi_lascl]], [[slascl]], [[dlascl]], [[clascl]], [[zlascl]].
interface f77_lascl
!> Original interface for SLASCL
!> See also: [[mfi_lascl]], [[lascl]].
!> SLASCL multiplies a matrix by a scalar, with overflow protection.
pure subroutine slascl(type, kl, ku, cfrom, cto, m, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: type
    real(REAL32), intent(in) :: cfrom
    real(REAL32), intent(in) :: cto
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DLASCL
!> See also: [[mfi_lascl]], [[lascl]].
!> DLASCL multiplies a matrix by a scalar, with overflow protection.
pure subroutine dlascl(type, kl, ku, cfrom, cto, m, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: type
    real(REAL64), intent(in) :: cfrom
    real(REAL64), intent(in) :: cto
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CLASCL
!> See also: [[mfi_lascl]], [[lascl]].
!> CLASCL multiplies a matrix by a scalar, with overflow protection.
pure subroutine clascl(type, kl, ku, cfrom, cto, m, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: type
    real(REAL32), intent(in) :: cfrom
    real(REAL32), intent(in) :: cto
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZLASCL
!> See also: [[mfi_lascl]], [[lascl]].
!> ZLASCL multiplies a matrix by a scalar, with overflow protection.
pure subroutine zlascl(type, kl, ku, cfrom, cto, m, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: type
    real(REAL64), intent(in) :: cfrom
    real(REAL64), intent(in) :: cto
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

