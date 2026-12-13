module f77_lapack_hpgv
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPGV.
!> Supports c, z.
!> See also: [[mfi_hpgv]], [[chpgv]], [[zhpgv]].
interface f77_hpgv
!> Original interface for CHPGV
!> See also: [[mfi_hpgv]], [[hpgv]].
!> CHPGV computes eigenvalues and, optionally, eigenvectors of a
!> generalized symmetric/Hermitian eigenproblem in packed storage.
pure subroutine chpgv(itype, jobz, uplo, n, ap, bp, w, z, ldz, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: bp(*)
    complex(REAL32), intent(inout) :: z(ldz,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for ZHPGV
!> See also: [[mfi_hpgv]], [[hpgv]].
!> ZHPGV computes eigenvalues and, optionally, eigenvectors of a
!> generalized symmetric/Hermitian eigenproblem in packed storage.
pure subroutine zhpgv(itype, jobz, uplo, n, ap, bp, w, z, ldz, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: bp(*)
    complex(REAL64), intent(inout) :: z(ldz,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
end interface
end module

