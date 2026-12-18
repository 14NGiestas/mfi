module f77_lapack_hbgv
    use iso_fortran_env
    implicit none

!> Generic old style interface for HBGV.
!> Supports c, z.
!> See also: [[mfi_hbgv]], [[chbgv]], [[zhbgv]].
interface f77_hbgv
!> Original interface for CHBGV
!> See also: [[mfi_hbgv]], [[hbgv]].
!> CHBGV solves the generalized symmetric/Hermitian-definite
!> banded eigenproblem \( A x = \lambda B x \).
pure subroutine chbgv(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, &
                         work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldz
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: bb(ldbb,*)
    real(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHBGV
!> See also: [[mfi_hbgv]], [[hbgv]].
!> ZHBGV solves the generalized symmetric/Hermitian-definite
!> banded eigenproblem \( A x = \lambda B x \).
pure subroutine zhbgv(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, &
                         work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldz
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: bb(ldbb,*)
    real(REAL64), intent(out) :: w(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

