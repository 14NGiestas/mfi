module f77_lapack_ormlq
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORMLQ.
!> Supports s, d.
!> See also: [[mfi_ormlq]], [[sormlq]], [[dormlq]].
interface f77_ormlq
!> Original interface for SORMLQ
!> See also: [[mfi_ormlq]], [[ormlq]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> It is defined as the product of \( K \) elementary reflectors of order
!> \( M \), as returned by [[f77_gelqf:sgelqf]]:
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine sormlq(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for DORMLQ
!> See also: [[mfi_ormlq]], [[ormlq]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> It is defined as the product of \( K \) elementary reflectors of order
!> \( M \), as returned by [[f77_gelqf:dgelqf]]:
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine dormlq(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
end module

