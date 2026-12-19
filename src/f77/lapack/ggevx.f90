module f77_lapack_ggevx
    use iso_fortran_env
    implicit none

!> Generic old style interface for GGEVX.
!> Supports s, d, c, z.
!> See also: [[mfi_ggevx]], [[sggevx]], [[dggevx]], [[cggevx]], [[zggevx]].
interface f77_ggevx
!> Original interface for SGGEVX
!> See also: [[mfi_ggevx]], [[ggevx]].
!> SGGEVX computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a generalized eigenproblem, with balancing and
!> reciprocal condition numbers.
pure subroutine sggevx(balanc, jobvl, jobvr, sense, n, a, lda, b, ldb, alphar, alphai, beta, &
                         vl, ldvl, vr, ldvr, ilo, ihi, lscale, rscale, abnrm, bbnrm, &
                         rconde, rcondv, work, lwork, iwork, bwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: balanc
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    character, intent(in) :: sense
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: alphar(*)
    real(REAL32), intent(out) :: alphai(*)
    real(REAL32), intent(out) :: beta(*)
    real(REAL32), intent(out) :: vl(ldvl,*)
    real(REAL32), intent(out) :: vr(ldvr,*)
    real(REAL32), intent(out) :: lscale(*)
    real(REAL32), intent(out) :: rscale(*)
    real(REAL32), intent(out) :: abnrm
    real(REAL32), intent(out) :: bbnrm
    real(REAL32), intent(out) :: rconde(*)
    real(REAL32), intent(out) :: rcondv(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    logical, intent(out) :: bwork(*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGGEVX
!> See also: [[mfi_ggevx]], [[ggevx]].
!> DGGEVX computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a generalized eigenproblem, with balancing and
!> reciprocal condition numbers.
pure subroutine dggevx(balanc, jobvl, jobvr, sense, n, a, lda, b, ldb, alphar, alphai, beta, &
                         vl, ldvl, vr, ldvr, ilo, ihi, lscale, rscale, abnrm, bbnrm, &
                         rconde, rcondv, work, lwork, iwork, bwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: balanc
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    character, intent(in) :: sense
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: alphar(*)
    real(REAL64), intent(out) :: alphai(*)
    real(REAL64), intent(out) :: beta(*)
    real(REAL64), intent(out) :: vl(ldvl,*)
    real(REAL64), intent(out) :: vr(ldvr,*)
    real(REAL64), intent(out) :: lscale(*)
    real(REAL64), intent(out) :: rscale(*)
    real(REAL64), intent(out) :: abnrm
    real(REAL64), intent(out) :: bbnrm
    real(REAL64), intent(out) :: rconde(*)
    real(REAL64), intent(out) :: rcondv(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    logical, intent(out) :: bwork(*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGGEVX
!> See also: [[mfi_ggevx]], [[ggevx]].
!> CGGEVX computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a generalized eigenproblem, with balancing and
!> reciprocal condition numbers.
pure subroutine cggevx(balanc, jobvl, jobvr, sense, n, a, lda, b, ldb, alpha, beta, &
                         vl, ldvl, vr, ldvr, ilo, ihi, lscale, rscale, abnrm, bbnrm, &
                         rconde, rcondv, work, lwork, rwork, iwork, bwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: balanc
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    character, intent(in) :: sense
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: alpha(*)
    complex(REAL32), intent(out) :: beta(*)
    complex(REAL32), intent(out) :: vl(ldvl,*)
    complex(REAL32), intent(out) :: vr(ldvr,*)
    real(REAL32), intent(out) :: rwork(*)
    real(REAL32), intent(out) :: lscale(*)
    real(REAL32), intent(out) :: rscale(*)
    real(REAL32), intent(out) :: abnrm
    real(REAL32), intent(out) :: bbnrm
    real(REAL32), intent(out) :: rconde(*)
    real(REAL32), intent(out) :: rcondv(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    logical, intent(out) :: bwork(*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGGEVX
!> See also: [[mfi_ggevx]], [[ggevx]].
!> ZGGEVX computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a generalized eigenproblem, with balancing and
!> reciprocal condition numbers.
pure subroutine zggevx(balanc, jobvl, jobvr, sense, n, a, lda, b, ldb, alpha, beta, &
                         vl, ldvl, vr, ldvr, ilo, ihi, lscale, rscale, abnrm, bbnrm, &
                         rconde, rcondv, work, lwork, rwork, iwork, bwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: balanc
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    character, intent(in) :: sense
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: alpha(*)
    complex(REAL64), intent(out) :: beta(*)
    complex(REAL64), intent(out) :: vl(ldvl,*)
    complex(REAL64), intent(out) :: vr(ldvr,*)
    real(REAL64), intent(out) :: rwork(*)
    real(REAL64), intent(out) :: lscale(*)
    real(REAL64), intent(out) :: rscale(*)
    real(REAL64), intent(out) :: abnrm
    real(REAL64), intent(out) :: bbnrm
    real(REAL64), intent(out) :: rconde(*)
    real(REAL64), intent(out) :: rcondv(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    logical, intent(out) :: bwork(*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
end interface
end module

