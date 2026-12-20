module f77_lapack_tgevc
    use iso_fortran_env
    implicit none

!> Generic old style interface for TGEVC.
!> Supports s, d, c, z.
!> See also: [[mfi_tgevc]], [[stgevc]], [[dtgevc]], [[ctgevc]], [[ztgevc]].
interface f77_tgevc
!> Original interface for STGEVC
!> See also: [[mfi_tgevc]], [[tgevc]].
!> STGEVC computes generalized eigenvectors of a matrix pair in
!> generalized Schur form, optionally back-transforming them.
pure subroutine stgevc(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, &
                         work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: howmny
    logical, intent(inout) :: select(*)
    real(REAL32), intent(in) :: s(lds,*)
    real(REAL32), intent(in) :: p(ldp,*)
    real(REAL32), intent(inout) :: vl(ldvl,*)
    real(REAL32), intent(inout) :: vr(ldvr,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lds
    integer, intent(in) :: ldp
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: mm
end subroutine
!> Original interface for DTGEVC
!> See also: [[mfi_tgevc]], [[tgevc]].
!> DTGEVC computes generalized eigenvectors of a matrix pair in
!> generalized Schur form, optionally back-transforming them.
pure subroutine dtgevc(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, &
                         work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: howmny
    logical, intent(inout) :: select(*)
    real(REAL64), intent(in) :: s(lds,*)
    real(REAL64), intent(in) :: p(ldp,*)
    real(REAL64), intent(inout) :: vl(ldvl,*)
    real(REAL64), intent(inout) :: vr(ldvr,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lds
    integer, intent(in) :: ldp
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: mm
end subroutine
!> Original interface for CTGEVC
!> See also: [[mfi_tgevc]], [[tgevc]].
!> CTGEVC computes generalized eigenvectors of a matrix pair in
!> generalized Schur form, optionally back-transforming them.
pure subroutine ctgevc(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, &
                         work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: howmny
    logical, intent(inout) :: select(*)
    complex(REAL32), intent(in) :: s(lds,*)
    complex(REAL32), intent(in) :: p(ldp,*)
    complex(REAL32), intent(inout) :: vl(ldvl,*)
    complex(REAL32), intent(inout) :: vr(ldvr,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: m
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lds
    integer, intent(in) :: ldp
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: mm
end subroutine
!> Original interface for ZTGEVC
!> See also: [[mfi_tgevc]], [[tgevc]].
!> ZTGEVC computes generalized eigenvectors of a matrix pair in
!> generalized Schur form, optionally back-transforming them.
pure subroutine ztgevc(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, &
                         work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: howmny
    logical, intent(inout) :: select(*)
    complex(REAL64), intent(in) :: s(lds,*)
    complex(REAL64), intent(in) :: p(ldp,*)
    complex(REAL64), intent(inout) :: vl(ldvl,*)
    complex(REAL64), intent(inout) :: vr(ldvr,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: m
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lds
    integer, intent(in) :: ldp
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: mm
end subroutine
end interface
end module

