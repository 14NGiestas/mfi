module f77_lapack_hpgst
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPGST.
!> Supports c, z.
!> See also: [[mfi_hpgst]], [[chpgst]], [[zhpgst]].
interface f77_hpgst
!> Original interface for CHPGST
!> See also: [[mfi_hpgst]], [[hpgst]].
!> CHPGST reduces a symmetric/Hermitian positive-definite
!> generalized eigenproblem to standard form, using packed storage.
pure subroutine chpgst(itype, uplo, n, ap, bp, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: itype
    integer, intent(in) :: n
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(in) :: bp(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHPGST
!> See also: [[mfi_hpgst]], [[hpgst]].
!> ZHPGST reduces a symmetric/Hermitian positive-definite
!> generalized eigenproblem to standard form, using packed storage.
pure subroutine zhpgst(itype, uplo, n, ap, bp, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: itype
    integer, intent(in) :: n
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(in) :: bp(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

