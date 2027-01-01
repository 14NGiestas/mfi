module f77_lapack_gghrd
    use iso_fortran_env
    implicit none

!> Generic old style interface for GGHRD.
!> Supports s, d, c, z.
!> See also: [[mfi_gghrd]], [[sgghrd]], [[dgghrd]], [[cgghrd]], [[zgghrd]].
interface f77_gghrd
!> Original interface for SGGHRD
!> See also: [[mfi_gghrd]], [[gghrd]].
!> SGGHRD reduces a pair of matrices (A,B) to generalized upper
!> Hessenberg form using orthogonal/unitary transformations.
pure subroutine sgghrd(compq, compz, n, ilo, ihi, a, lda, b, ldb, q, ldq, z, ldz, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: compq
    character, intent(in) :: compz
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: q(ldq,*)
    real(REAL32), intent(inout) :: z(ldz,*)
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    integer, intent(out) :: info
end subroutine
!> Original interface for DGGHRD
!> See also: [[mfi_gghrd]], [[gghrd]].
!> DGGHRD reduces a pair of matrices (A,B) to generalized upper
!> Hessenberg form using orthogonal/unitary transformations.
pure subroutine dgghrd(compq, compz, n, ilo, ihi, a, lda, b, ldb, q, ldq, z, ldz, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: compq
    character, intent(in) :: compz
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: q(ldq,*)
    real(REAL64), intent(inout) :: z(ldz,*)
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    integer, intent(out) :: info
end subroutine
!> Original interface for CGGHRD
!> See also: [[mfi_gghrd]], [[gghrd]].
!> CGGHRD reduces a pair of matrices (A,B) to generalized upper
!> Hessenberg form using orthogonal/unitary transformations.
pure subroutine cgghrd(compq, compz, n, ilo, ihi, a, lda, b, ldb, q, ldq, z, ldz, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: compq
    character, intent(in) :: compz
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: q(ldq,*)
    complex(REAL32), intent(inout) :: z(ldz,*)
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    integer, intent(out) :: info
end subroutine
!> Original interface for ZGGHRD
!> See also: [[mfi_gghrd]], [[gghrd]].
!> ZGGHRD reduces a pair of matrices (A,B) to generalized upper
!> Hessenberg form using orthogonal/unitary transformations.
pure subroutine zgghrd(compq, compz, n, ilo, ihi, a, lda, b, ldb, q, ldq, z, ldz, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: compq
    character, intent(in) :: compz
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: q(ldq,*)
    complex(REAL64), intent(inout) :: z(ldz,*)
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    integer, intent(out) :: info
end subroutine
end interface
end module

