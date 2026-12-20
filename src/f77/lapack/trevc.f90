module f77_lapack_trevc
    use iso_fortran_env
    implicit none

!> Generic old style interface for TREVC.
!> Supports s, d, c, z.
!> See also: [[mfi_trevc]], [[strevc]], [[dtrevc]], [[ctrevc]], [[ztrevc]].
interface f77_trevc
!> Original interface for STREVC
!> See also: [[mfi_trevc]], [[trevc]].
!> STREVC computes the eigenvectors of a triangular or
!> quasi-triangular matrix (Schur form), optionally back-transforming them.
pure subroutine strevc(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, &
                         work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: howmny
    logical, intent(inout) :: select(*)
    real(REAL32), intent(in) :: t(ldt,*)
    real(REAL32), intent(inout) :: vl(ldvl,*)
    real(REAL32), intent(inout) :: vr(ldvr,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: mm
end subroutine
!> Original interface for DTREVC
!> See also: [[mfi_trevc]], [[trevc]].
!> DTREVC computes the eigenvectors of a triangular or
!> quasi-triangular matrix (Schur form), optionally back-transforming them.
pure subroutine dtrevc(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, &
                         work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: howmny
    logical, intent(inout) :: select(*)
    real(REAL64), intent(in) :: t(ldt,*)
    real(REAL64), intent(inout) :: vl(ldvl,*)
    real(REAL64), intent(inout) :: vr(ldvr,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: mm
end subroutine
!> Original interface for CTREVC
!> See also: [[mfi_trevc]], [[trevc]].
!> CTREVC computes the eigenvectors of a triangular or
!> quasi-triangular matrix (Schur form), optionally back-transforming them.
pure subroutine ctrevc(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, &
                         work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: howmny
    logical, intent(inout) :: select(*)
    complex(REAL32), intent(in) :: t(ldt,*)
    complex(REAL32), intent(inout) :: vl(ldvl,*)
    complex(REAL32), intent(inout) :: vr(ldvr,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: m
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: mm
end subroutine
!> Original interface for ZTREVC
!> See also: [[mfi_trevc]], [[trevc]].
!> ZTREVC computes the eigenvectors of a triangular or
!> quasi-triangular matrix (Schur form), optionally back-transforming them.
pure subroutine ztrevc(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, &
                         work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: howmny
    logical, intent(inout) :: select(*)
    complex(REAL64), intent(in) :: t(ldt,*)
    complex(REAL64), intent(inout) :: vl(ldvl,*)
    complex(REAL64), intent(inout) :: vr(ldvr,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: m
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: mm
end subroutine
end interface
end module

