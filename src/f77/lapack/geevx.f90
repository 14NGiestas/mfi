module f77_lapack_geevx
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEEVX.
!> Supports s, d, c, z.
!> See also: [[mfi_geevx]], [[sgeevx]], [[dgeevx]], [[cgeevx]], [[zgeevx]].
interface f77_geevx
!> Original interface for SGEEVX
!> See also: [[mfi_geevx]], [[geevx]].
!> SGEEVX computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix, with reciprocal condition
!> numbers and error bounds.
pure subroutine sgeevx(balanc, jobvl, jobvr, sense, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, ilo, ihi, &
                         scale, abnrm, rconde, rcondv, work, lwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: balanc
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    character, intent(in) :: sense
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: wr(*)
    real(REAL32), intent(out) :: wi(*)
    real(REAL32), intent(out) :: vl(ldvl,*)
    real(REAL32), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: iwork(*)
    real(REAL32), intent(out) :: scale(*)
    real(REAL32), intent(out) :: abnrm
    real(REAL32), intent(out) :: rconde(*)
    real(REAL32), intent(out) :: rcondv(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGEEVX
!> See also: [[mfi_geevx]], [[geevx]].
!> DGEEVX computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix, with reciprocal condition
!> numbers and error bounds.
pure subroutine dgeevx(balanc, jobvl, jobvr, sense, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, ilo, ihi, &
                         scale, abnrm, rconde, rcondv, work, lwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: balanc
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    character, intent(in) :: sense
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: wr(*)
    real(REAL64), intent(out) :: wi(*)
    real(REAL64), intent(out) :: vl(ldvl,*)
    real(REAL64), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: iwork(*)
    real(REAL64), intent(out) :: scale(*)
    real(REAL64), intent(out) :: abnrm
    real(REAL64), intent(out) :: rconde(*)
    real(REAL64), intent(out) :: rcondv(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGEEVX
!> See also: [[mfi_geevx]], [[geevx]].
!> CGEEVX computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix, with reciprocal condition
!> numbers and error bounds.
pure subroutine cgeevx(balanc, jobvl, jobvr, sense, n, a, lda, w, vl, ldvl, vr, ldvr, ilo, ihi, &
                         scale, abnrm, rconde, rcondv, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: balanc
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    character, intent(in) :: sense
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: vl(ldvl,*)
    complex(REAL32), intent(out) :: vr(ldvr,*)
    real(REAL32), intent(out) :: rwork(*)
    real(REAL32), intent(out) :: scale(*)
    real(REAL32), intent(out) :: abnrm
    real(REAL32), intent(out) :: rconde(*)
    real(REAL32), intent(out) :: rcondv(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGEEVX
!> See also: [[mfi_geevx]], [[geevx]].
!> ZGEEVX computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix, with reciprocal condition
!> numbers and error bounds.
pure subroutine zgeevx(balanc, jobvl, jobvr, sense, n, a, lda, w, vl, ldvl, vr, ldvr, ilo, ihi, &
                         scale, abnrm, rconde, rcondv, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: balanc
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    character, intent(in) :: sense
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: w(*)
    complex(REAL64), intent(out) :: vl(ldvl,*)
    complex(REAL64), intent(out) :: vr(ldvr,*)
    real(REAL64), intent(out) :: rwork(*)
    real(REAL64), intent(out) :: scale(*)
    real(REAL64), intent(out) :: abnrm
    real(REAL64), intent(out) :: rconde(*)
    real(REAL64), intent(out) :: rcondv(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
end interface
end module

