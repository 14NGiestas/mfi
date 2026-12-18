module f77_lapack_hpgvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPGVX.
!> Supports c, z.
!> See also: [[mfi_hpgvx]], [[chpgvx]], [[zhpgvx]].
interface f77_hpgvx
!> Original interface for CHPGVX
!> See also: [[mfi_hpgvx]], [[hpgvx]].
!> CHPGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a generalized symmetric/Hermitian-definite eigenproblem
!> with both matrices in packed storage.
pure subroutine chpgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m, w, &
                         z, ldz, work, &
                         rwork, iwork, ifail, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: bp(*)
    real(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHPGVX
!> See also: [[mfi_hpgvx]], [[hpgvx]].
!> ZHPGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a generalized symmetric/Hermitian-definite eigenproblem
!> with both matrices in packed storage.
pure subroutine zhpgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m, w, &
                         z, ldz, work, &
                         rwork, iwork, ifail, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: bp(*)
    real(REAL64), intent(out) :: w(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
end interface
end module


!> Umbrella module - re-exports all per-routine interfaces
