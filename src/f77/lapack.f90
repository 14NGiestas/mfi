!> Improved and original F77 interfaces for LAPACK
module f77_lapack
use iso_fortran_env
implicit none

!> Generic old style interface for GEQP3.
!> Supports s, d, c, z.
!> See also: [[mfi_geqp3]], [[sgeqp3]], [[dgeqp3]], [[cgeqp3]], [[zgeqp3]].
interface f77_geqp3
!> Original interface for SGEQP3
!> See also: [[mfi_geqp3]], [[geqp3]].
!> SGEQP3 computes a QR factorization with column pivoting.
pure subroutine sgeqp3(m, n, a, lda, jpvt, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: tau(*)
    integer, intent(inout) :: jpvt(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGEQP3
!> See also: [[mfi_geqp3]], [[geqp3]].
!> DGEQP3 computes a QR factorization with column pivoting.
pure subroutine dgeqp3(m, n, a, lda, jpvt, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: tau(*)
    integer, intent(inout) :: jpvt(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGEQP3
!> See also: [[mfi_geqp3]], [[geqp3]].
!> CGEQP3 computes a QR factorization with column pivoting.
pure subroutine cgeqp3(m, n, a, lda, jpvt, tau, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: tau(*)
    integer, intent(inout) :: jpvt(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGEQP3
!> See also: [[mfi_geqp3]], [[geqp3]].
!> ZGEQP3 computes a QR factorization with column pivoting.
pure subroutine zgeqp3(m, n, a, lda, jpvt, tau, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: tau(*)
    integer, intent(inout) :: jpvt(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GEQR2.
!> Supports s, d, c, z.
!> See also: [[mfi_geqr2]], [[sgeqr2]], [[dgeqr2]], [[cgeqr2]], [[zgeqr2]].
interface f77_geqr2
!> Original interface for SGEQR2
!> See also: [[mfi_geqr2]], [[geqr2]].
pure subroutine sgeqr2(m,n,a,lda,tau,work,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: tau(*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGEQR2
!> See also: [[mfi_geqr2]], [[geqr2]].
pure subroutine dgeqr2(m,n,a,lda,tau,work,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: tau(*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGEQR2
!> See also: [[mfi_geqr2]], [[geqr2]].
pure subroutine cgeqr2(m,n,a,lda,tau,work,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: tau(*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGEQR2
!> See also: [[mfi_geqr2]], [[geqr2]].
pure subroutine zgeqr2(m,n,a,lda,tau,work,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: tau(*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
!> Generic old style interface for GERQ2.
!> Supports s, d, c, z.
!> See also: [[mfi_gerq2]], [[sgerq2]], [[dgerq2]], [[cgerq2]], [[zgerq2]].
interface f77_gerq2
!> Original interface for SGERQ2
!> See also: [[mfi_gerq2]], [[gerq2]].
pure subroutine sgerq2(m,n,a,lda,tau,work,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: tau(*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGERQ2
!> See also: [[mfi_gerq2]], [[gerq2]].
pure subroutine dgerq2(m,n,a,lda,tau,work,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: tau(*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGERQ2
!> See also: [[mfi_gerq2]], [[gerq2]].
pure subroutine cgerq2(m,n,a,lda,tau,work,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: tau(*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGERQ2
!> See also: [[mfi_gerq2]], [[gerq2]].
pure subroutine zgerq2(m,n,a,lda,tau,work,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: tau(*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
!> Generic old style interface for GELQF.
!> Supports s, d, c, z.
!> See also: [[mfi_gelqf]], [[sgelqf]], [[dgelqf]], [[cgelqf]], [[zgelqf]].
interface f77_gelqf
!> Original interface for SGELQF
!> See also: [[mfi_gelqf]], [[gelqf]].
pure subroutine sgelqf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for DGELQF
!> See also: [[mfi_gelqf]], [[gelqf]].
pure subroutine dgelqf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL64), intent(inout) :: work(*)
end subroutine
!> Original interface for CGELQF
!> See also: [[mfi_gelqf]], [[gelqf]].
pure subroutine cgelqf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for ZGELQF
!> See also: [[mfi_gelqf]], [[gelqf]].
pure subroutine zgelqf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL64), intent(inout) :: work(*)
end subroutine
end interface
!> Generic old style interface for GEQLF.
!> Supports s, d, c, z.
!> See also: [[mfi_geqlf]], [[sgeqlf]], [[dgeqlf]], [[cgeqlf]], [[zgeqlf]].
interface f77_geqlf
!> Original interface for SGEQLF
!> See also: [[mfi_geqlf]], [[geqlf]].
pure subroutine sgeqlf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for DGEQLF
!> See also: [[mfi_geqlf]], [[geqlf]].
pure subroutine dgeqlf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL64), intent(inout) :: work(*)
end subroutine
!> Original interface for CGEQLF
!> See also: [[mfi_geqlf]], [[geqlf]].
pure subroutine cgeqlf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for ZGEQLF
!> See also: [[mfi_geqlf]], [[geqlf]].
pure subroutine zgeqlf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL64), intent(inout) :: work(*)
end subroutine
end interface
!> Generic old style interface for GEQRF.
!> Supports s, d, c, z.
!> See also: [[mfi_geqrf]], [[sgeqrf]], [[dgeqrf]], [[cgeqrf]], [[zgeqrf]].
interface f77_geqrf
!> Original interface for SGEQRF
!> See also: [[mfi_geqrf]], [[geqrf]].
pure subroutine sgeqrf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for DGEQRF
!> See also: [[mfi_geqrf]], [[geqrf]].
pure subroutine dgeqrf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL64), intent(inout) :: work(*)
end subroutine
!> Original interface for CGEQRF
!> See also: [[mfi_geqrf]], [[geqrf]].
pure subroutine cgeqrf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for ZGEQRF
!> See also: [[mfi_geqrf]], [[geqrf]].
pure subroutine zgeqrf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL64), intent(inout) :: work(*)
end subroutine
end interface
!> Generic old style interface for GERQF.
!> Supports s, d, c, z.
!> See also: [[mfi_gerqf]], [[sgerqf]], [[dgerqf]], [[cgerqf]], [[zgerqf]].
interface f77_gerqf
!> Original interface for SGERQF
!> See also: [[mfi_gerqf]], [[gerqf]].
pure subroutine sgerqf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for DGERQF
!> See also: [[mfi_gerqf]], [[gerqf]].
pure subroutine dgerqf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL64), intent(inout) :: work(*)
end subroutine
!> Original interface for CGERQF
!> See also: [[mfi_gerqf]], [[gerqf]].
pure subroutine cgerqf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for ZGERQF
!> See also: [[mfi_gerqf]], [[gerqf]].
pure subroutine zgerqf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL64), intent(inout) :: work(*)
end subroutine
end interface
!> Generic old style interface for GETRF.
!> Supports s, d, c, z.
!> See also: [[mfi_getrf]], [[sgetrf]], [[dgetrf]], [[cgetrf]], [[zgetrf]].
interface f77_getrf
!> Original interface for SGETRF
!> See also: [[mfi_getrf]], [[getrf]].
pure subroutine sgetrf(m,n,a,lda,ipiv,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGETRF
!> See also: [[mfi_getrf]], [[getrf]].
pure subroutine dgetrf(m,n,a,lda,ipiv,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGETRF
!> See also: [[mfi_getrf]], [[getrf]].
pure subroutine cgetrf(m,n,a,lda,ipiv,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGETRF
!> See also: [[mfi_getrf]], [[getrf]].
pure subroutine zgetrf(m,n,a,lda,ipiv,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
!> Generic old style interface for GETF2.
!> Supports s, d, c, z.
!> See also: [[mfi_getf2]], [[sgetf2]], [[dgetf2]], [[cgetf2]], [[zgetf2]].
interface f77_getf2
!> Original interface for SGETF2
!> See also: [[mfi_getf2]], [[getf2]].
pure subroutine sgetf2(m,n,a,lda,ipiv,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGETF2
!> See also: [[mfi_getf2]], [[getf2]].
pure subroutine dgetf2(m,n,a,lda,ipiv,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGETF2
!> See also: [[mfi_getf2]], [[getf2]].
pure subroutine cgetf2(m,n,a,lda,ipiv,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGETF2
!> See also: [[mfi_getf2]], [[getf2]].
pure subroutine zgetf2(m,n,a,lda,ipiv,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
!> Generic old style interface for GETRI.
!> Supports s, d, c, z.
!> See also: [[mfi_getri]], [[sgetri]], [[dgetri]], [[cgetri]], [[zgetri]].
interface f77_getri
!> Original interface for SGETRI
!> See also: [[mfi_getri]], [[getri]].
pure subroutine sgetri(n,a,lda,ipiv,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGETRI
!> See also: [[mfi_getri]], [[getri]].
pure subroutine dgetri(n,a,lda,ipiv,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGETRI
!> See also: [[mfi_getri]], [[getri]].
pure subroutine cgetri(n,a,lda,ipiv,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGETRI
!> See also: [[mfi_getri]], [[getri]].
pure subroutine zgetri(n,a,lda,ipiv,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GETRS.
!> Supports s, d, c, z.
!> See also: [[mfi_getrs]], [[sgetrs]], [[dgetrs]], [[cgetrs]], [[zgetrs]].
interface f77_getrs
!> Original interface for SGETRS
!> See also: [[mfi_getrs]], [[getrs]].
pure subroutine sgetrs(trans,n,nrhs,a,lda,ipiv,b,ldb,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    character, intent(in) :: trans
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DGETRS
!> See also: [[mfi_getrs]], [[getrs]].
pure subroutine dgetrs(trans,n,nrhs,a,lda,ipiv,b,ldb,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    character, intent(in) :: trans
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CGETRS
!> See also: [[mfi_getrs]], [[getrs]].
pure subroutine cgetrs(trans,n,nrhs,a,lda,ipiv,b,ldb,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    character, intent(in) :: trans
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZGETRS
!> See also: [[mfi_getrs]], [[getrs]].
pure subroutine zgetrs(trans,n,nrhs,a,lda,ipiv,b,ldb,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    character, intent(in) :: trans
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for HETRF.
!> Supports c, z.
!> See also: [[mfi_hetrf]], [[chetrf]], [[zhetrf]].
interface f77_hetrf
!> Original interface for CHETRF
!> See also: [[mfi_hetrf]], [[hetrf]].
pure subroutine chetrf(uplo, n, a, lda, ipiv, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZHETRF
!> See also: [[mfi_hetrf]], [[hetrf]].
pure subroutine zhetrf(uplo, n, a, lda, ipiv, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for HEGV.
!> Supports c, z.
!> See also: [[mfi_hegv]], [[chegv]], [[zhegv]].
interface f77_hegv
!> Original interface for CHEGV
!> See also: [[mfi_hegv]], [[hegv]].
pure subroutine chegv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: itype
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: rwork(*)
end subroutine
!> Original interface for ZHEGV
!> See also: [[mfi_hegv]], [[hegv]].
pure subroutine zhegv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: itype
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: rwork(*)
end subroutine
end interface
!> Generic old style interface for HEEVD.
!> Supports c, z.
!> See also: [[mfi_heevd]], [[cheevd]], [[zheevd]].
interface f77_heevd
!> Original interface for CHEEVD
!> See also: [[mfi_heevd]], [[heevd]].
pure subroutine cheevd(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(in) :: lrwork
    integer, intent(in) :: liwork
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(inout) :: iwork(*)
end subroutine
!> Original interface for ZHEEVD
!> See also: [[mfi_heevd]], [[heevd]].
pure subroutine zheevd(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(in) :: lrwork
    integer, intent(in) :: liwork
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(inout) :: iwork(*)
end subroutine
end interface
!> Generic old style interface for GEEV.
!> Supports s, d, c, z.
!> See also: [[mfi_geev]], [[sgeev]], [[dgeev]], [[cgeev]], [[zgeev]].
interface f77_geev
!> Original interface for SGEEV
!> See also: [[mfi_geev]], [[geev]].
!> SGEEV computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix.
pure subroutine sgeev(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: wr(*)
    real(REAL32), intent(out) :: wi(*)
    real(REAL32), intent(out) :: vl(ldvl,*)
    real(REAL32), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGEEV
!> See also: [[mfi_geev]], [[geev]].
!> DGEEV computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix.
pure subroutine dgeev(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: wr(*)
    real(REAL64), intent(out) :: wi(*)
    real(REAL64), intent(out) :: vl(ldvl,*)
    real(REAL64), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGEEV
!> See also: [[mfi_geev]], [[geev]].
!> CGEEV computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix.
pure subroutine cgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: vl(ldvl,*)
    complex(REAL32), intent(out) :: vr(ldvr,*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGEEV
!> See also: [[mfi_geev]], [[geev]].
!> ZGEEV computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix.
pure subroutine zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: w(*)
    complex(REAL64), intent(out) :: vl(ldvl,*)
    complex(REAL64), intent(out) :: vr(ldvr,*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GGEV.
!> Supports s, d, c, z.
!> See also: [[mfi_ggev]], [[sggev]], [[dggev]], [[cggev]], [[zggev]].
interface f77_ggev
!> Original interface for SGGEV
!> See also: [[mfi_ggev]], [[ggev]].
!> SGGEV computes eigenvalues and, optionally, left and/or right
!> eigenvectors of a generalized eigenproblem \( A x = \lambda B x \).
pure subroutine sggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, vl, ldvl, vr, ldvr, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: alphar(*)
    real(REAL32), intent(out) :: alphai(*)
    real(REAL32), intent(out) :: beta(*)
    real(REAL32), intent(out) :: vl(ldvl,*)
    real(REAL32), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGGEV
!> See also: [[mfi_ggev]], [[ggev]].
!> DGGEV computes eigenvalues and, optionally, left and/or right
!> eigenvectors of a generalized eigenproblem \( A x = \lambda B x \).
pure subroutine dggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, vl, ldvl, vr, ldvr, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: alphar(*)
    real(REAL64), intent(out) :: alphai(*)
    real(REAL64), intent(out) :: beta(*)
    real(REAL64), intent(out) :: vl(ldvl,*)
    real(REAL64), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGGEV
!> See also: [[mfi_ggev]], [[ggev]].
!> CGGEV computes eigenvalues and, optionally, left and/or right
!> eigenvectors of a generalized eigenproblem \( A x = \lambda B x \).
!> RWORK is dimension (8*N).
pure subroutine cggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: alpha(*)
    complex(REAL32), intent(out) :: beta(*)
    complex(REAL32), intent(out) :: vl(ldvl,*)
    complex(REAL32), intent(out) :: vr(ldvr,*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGGEV
!> See also: [[mfi_ggev]], [[ggev]].
!> ZGGEV computes eigenvalues and, optionally, left and/or right
!> eigenvectors of a generalized eigenproblem \( A x = \lambda B x \).
!> RWORK is dimension (8*N).
pure subroutine zggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: alpha(*)
    complex(REAL64), intent(out) :: beta(*)
    complex(REAL64), intent(out) :: vl(ldvl,*)
    complex(REAL64), intent(out) :: vr(ldvr,*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GESDD.
!> Supports s, d, c, z.
!> See also: [[mfi_gesdd]], [[sgesdd]], [[dgesdd]], [[cgesdd]], [[zgesdd]].
interface f77_gesdd
!> Original interface for SGESDD
!> See also: [[mfi_gesdd]], [[gesdd]].
!> SGESDD computes the singular value decomposition using a
!> divide and conquer algorithm.
pure subroutine sgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: u(ldu,*)
    real(REAL32), intent(out) :: vt(ldvt,*)
    real(REAL32), intent(out) :: s(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGESDD
!> See also: [[mfi_gesdd]], [[gesdd]].
!> DGESDD computes the singular value decomposition using a
!> divide and conquer algorithm.
pure subroutine dgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: u(ldu,*)
    real(REAL64), intent(out) :: vt(ldvt,*)
    real(REAL64), intent(out) :: s(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGESDD
!> See also: [[mfi_gesdd]], [[gesdd]].
!> CGESDD computes the singular value decomposition using a
!> divide and conquer algorithm.
pure subroutine cgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: u(ldu,*)
    complex(REAL32), intent(out) :: vt(ldvt,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGESDD
!> See also: [[mfi_gesdd]], [[gesdd]].
!> ZGESDD computes the singular value decomposition using a
!> divide and conquer algorithm.
pure subroutine zgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: u(ldu,*)
    complex(REAL64), intent(out) :: vt(ldvt,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GESVD.
!> Supports s, d, c, z.
!> See also: [[mfi_gesvd]], [[sgesvd]], [[dgesvd]], [[cgesvd]], [[zgesvd]].
interface f77_gesvd
!> Original interface for SGESVD
!> See also: [[mfi_gesvd]], [[gesvd]].
pure subroutine sgesvd(jobu,jobvt,m,n,a,lda,s,u,ldu,vt,ldvt,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: u(ldu,*)
    real(REAL32), intent(out) :: vt(ldvt,*)
    integer, intent(out) :: info
    character, intent(in) :: jobu
    character, intent(in) :: jobvt
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
    real(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for DGESVD
!> See also: [[mfi_gesvd]], [[gesvd]].
pure subroutine dgesvd(jobu,jobvt,m,n,a,lda,s,u,ldu,vt,ldvt,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: u(ldu,*)
    real(REAL64), intent(out) :: vt(ldvt,*)
    integer, intent(out) :: info
    character, intent(in) :: jobu
    character, intent(in) :: jobvt
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
    real(REAL64), intent(inout) :: work(*)
end subroutine
!> Original interface for CGESVD
!> See also: [[mfi_gesvd]], [[gesvd]].
pure subroutine cgesvd(jobu,jobvt,m,n,a,lda,s,u,ldu,vt,ldvt,work,lwork,rwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: s(*)
    complex(REAL32), intent(out) :: u(ldu,*)
    complex(REAL32), intent(out) :: vt(ldvt,*)
    integer, intent(out) :: info
    character, intent(in) :: jobu
    character, intent(in) :: jobvt
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: rwork(*)
end subroutine
!> Original interface for ZGESVD
!> See also: [[mfi_gesvd]], [[gesvd]].
pure subroutine zgesvd(jobu,jobvt,m,n,a,lda,s,u,ldu,vt,ldvt,work,lwork,rwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: s(*)
    complex(REAL64), intent(out) :: u(ldu,*)
    complex(REAL64), intent(out) :: vt(ldvt,*)
    integer, intent(out) :: info
    character, intent(in) :: jobu
    character, intent(in) :: jobvt
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: rwork(*)
end subroutine
end interface
!> Generic old style interface for POTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_potrf]], [[spotrf]], [[dpotrf]], [[cpotrf]], [[zpotrf]].
interface f77_potrf
!> Original interface for SPOTRF
!> See also: [[mfi_potrf]], [[potrf]].
pure subroutine spotrf(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for DPOTRF
!> See also: [[mfi_potrf]], [[potrf]].
pure subroutine dpotrf(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for CPOTRF
!> See also: [[mfi_potrf]], [[potrf]].
pure subroutine cpotrf(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPOTRF
!> See also: [[mfi_potrf]], [[potrf]].
pure subroutine zpotrf(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for PBTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_pbtrf]], [[spbtrf]], [[dpbtrf]], [[cpbtrf]], [[zpbtrf]].
interface f77_pbtrf
!> Original interface for SPBTRF
!> See also: [[mfi_pbtrf]], [[pbtrf]].
!> SPBTRF computes the Cholesky factorization of a positive
!> definite band matrix.
pure subroutine spbtrf(uplo, n, kd, ab, ldab, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DPBTRF
!> See also: [[mfi_pbtrf]], [[pbtrf]].
!> DPBTRF computes the Cholesky factorization of a positive
!> definite band matrix.
pure subroutine dpbtrf(uplo, n, kd, ab, ldab, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CPBTRF
!> See also: [[mfi_pbtrf]], [[pbtrf]].
!> CPBTRF computes the Cholesky factorization of a positive
!> definite band matrix.
pure subroutine cpbtrf(uplo, n, kd, ab, ldab, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZPBTRF
!> See also: [[mfi_pbtrf]], [[pbtrf]].
!> ZPBTRF computes the Cholesky factorization of a positive
!> definite band matrix.
pure subroutine zpbtrf(uplo, n, kd, ab, ldab, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
end interface
!> Generic old style interface for PBTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_pbtrs]], [[spbtrs]], [[dpbtrs]], [[cpbtrs]], [[zpbtrs]].
interface f77_pbtrs
!> Original interface for SPBTRS
!> See also: [[mfi_pbtrs]], [[pbtrs]].
!> SPBTRS solves a banded system using the Cholesky factorization
!> computed by ?pbtrf.
pure subroutine spbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPBTRS
!> See also: [[mfi_pbtrs]], [[pbtrs]].
!> DPBTRS solves a banded system using the Cholesky factorization
!> computed by ?pbtrf.
pure subroutine dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPBTRS
!> See also: [[mfi_pbtrs]], [[pbtrs]].
!> CPBTRS solves a banded system using the Cholesky factorization
!> computed by ?pbtrf.
pure subroutine cpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPBTRS
!> See also: [[mfi_pbtrs]], [[pbtrs]].
!> ZPBTRS solves a banded system using the Cholesky factorization
!> computed by ?pbtrf.
pure subroutine zpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for PBSV.
!> Supports s, d, c, z.
!> See also: [[mfi_pbsv]], [[spbsv]], [[dpbsv]], [[cpbsv]], [[zpbsv]].
interface f77_pbsv
!> Original interface for SPBSV
!> See also: [[mfi_pbsv]], [[pbsv]].
!> SPBSV solves a positive definite banded system of linear
!> equations \( A X = B \).
pure subroutine spbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPBSV
!> See also: [[mfi_pbsv]], [[pbsv]].
!> DPBSV solves a positive definite banded system of linear
!> equations \( A X = B \).
pure subroutine dpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPBSV
!> See also: [[mfi_pbsv]], [[pbsv]].
!> CPBSV solves a positive definite banded system of linear
!> equations \( A X = B \).
pure subroutine cpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPBSV
!> See also: [[mfi_pbsv]], [[pbsv]].
!> ZPBSV solves a positive definite banded system of linear
!> equations \( A X = B \).
pure subroutine zpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for GBTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_gbtrf]], [[sgbtrf]], [[dgbtrf]], [[cgbtrf]], [[zgbtrf]].
interface f77_gbtrf
!> Original interface for SGBTRF
!> See also: [[mfi_gbtrf]], [[gbtrf]].
!> SGBTRF computes an LU factorization of a general band matrix.
pure subroutine sgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DGBTRF
!> See also: [[mfi_gbtrf]], [[gbtrf]].
!> DGBTRF computes an LU factorization of a general band matrix.
pure subroutine dgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CGBTRF
!> See also: [[mfi_gbtrf]], [[gbtrf]].
!> CGBTRF computes an LU factorization of a general band matrix.
pure subroutine cgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZGBTRF
!> See also: [[mfi_gbtrf]], [[gbtrf]].
!> ZGBTRF computes an LU factorization of a general band matrix.
pure subroutine zgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(ldab,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: ldab
end subroutine
end interface
!> Generic old style interface for GBTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_gbtrs]], [[sgbtrs]], [[dgbtrs]], [[cgbtrs]], [[zgbtrs]].
interface f77_gbtrs
!> Original interface for SGBTRS
!> See also: [[mfi_gbtrs]], [[gbtrs]].
!> SGBTRS solves a banded system using the LU factorization
!> computed by ?gbtrf.
pure subroutine sgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    real(REAL32), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DGBTRS
!> See also: [[mfi_gbtrs]], [[gbtrs]].
!> DGBTRS solves a banded system using the LU factorization
!> computed by ?gbtrf.
pure subroutine dgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    real(REAL64), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CGBTRS
!> See also: [[mfi_gbtrs]], [[gbtrs]].
!> CGBTRS solves a banded system using the LU factorization
!> computed by ?gbtrf.
pure subroutine cgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    complex(REAL32), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZGBTRS
!> See also: [[mfi_gbtrs]], [[gbtrs]].
!> ZGBTRS solves a banded system using the LU factorization
!> computed by ?gbtrf.
pure subroutine zgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    complex(REAL64), intent(in) :: ab(ldab,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for GBSV.
!> Supports s, d, c, z.
!> See also: [[mfi_gbsv]], [[sgbsv]], [[dgbsv]], [[cgbsv]], [[zgbsv]].
interface f77_gbsv
!> Original interface for SGBSV
!> See also: [[mfi_gbsv]], [[gbsv]].
!> SGBSV solves a general banded system of linear equations
!> \( A X = B \).
pure subroutine sgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DGBSV
!> See also: [[mfi_gbsv]], [[gbsv]].
!> DGBSV solves a general banded system of linear equations
!> \( A X = B \).
pure subroutine dgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CGBSV
!> See also: [[mfi_gbsv]], [[gbsv]].
!> CGBSV solves a general banded system of linear equations
!> \( A X = B \).
pure subroutine cgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZGBSV
!> See also: [[mfi_gbsv]], [[gbsv]].
!> ZGBSV solves a general banded system of linear equations
!> \( A X = B \).
pure subroutine zgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for POTF2.
!> Supports s, d, c, z.
!> See also: [[mfi_potf2]], [[spotf2]], [[dpotf2]], [[cpotf2]], [[zpotf2]].
interface f77_potf2
!> Original interface for SPOTF2
!> See also: [[mfi_potf2]], [[potf2]].
pure subroutine spotf2(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for DPOTF2
!> See also: [[mfi_potf2]], [[potf2]].
pure subroutine dpotf2(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for CPOTF2
!> See also: [[mfi_potf2]], [[potf2]].
pure subroutine cpotf2(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPOTF2
!> See also: [[mfi_potf2]], [[potf2]].
pure subroutine zpotf2(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for PSTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_pstrf]], [[spstrf]], [[dpstrf]], [[cpstrf]], [[zpstrf]].
interface f77_pstrf
!> Original interface for SPSTRF
!> See also: [[mfi_pstrf]], [[pstrf]].
!> SPSTRF computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine spstrf(uplo, n, a, lda, piv, rank, tol, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tol
    integer, intent(out) :: piv(*)
    integer, intent(out) :: rank
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DPSTRF
!> See also: [[mfi_pstrf]], [[pstrf]].
!> DPSTRF computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine dpstrf(uplo, n, a, lda, piv, rank, tol, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tol
    integer, intent(out) :: piv(*)
    integer, intent(out) :: rank
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CPSTRF
!> See also: [[mfi_pstrf]], [[pstrf]].
!> CPSTRF computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine cpstrf(uplo, n, a, lda, piv, rank, tol, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tol
    integer, intent(out) :: piv(*)
    integer, intent(out) :: rank
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZPSTRF
!> See also: [[mfi_pstrf]], [[pstrf]].
!> ZPSTRF computes the Cholesky factorization with complete pivoting
!> of a symmetric/Hermitian positive semidefinite matrix.
pure subroutine zpstrf(uplo, n, a, lda, piv, rank, tol, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tol
    integer, intent(out) :: piv(*)
    integer, intent(out) :: rank
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
!> Generic old style interface for POTRI.
!> Supports s, d, c, z.
!> See also: [[mfi_potri]], [[spotri]], [[dpotri]], [[cpotri]], [[zpotri]].
interface f77_potri
!> Original interface for SPOTRI
!> See also: [[mfi_potri]], [[potri]].
pure subroutine spotri(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for DPOTRI
!> See also: [[mfi_potri]], [[potri]].
pure subroutine dpotri(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for CPOTRI
!> See also: [[mfi_potri]], [[potri]].
pure subroutine cpotri(uplo, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPOTRI
!> See also: [[mfi_potri]], [[potri]].
pure subroutine zpotri(uplo, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for POTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_potrs]], [[spotrs]], [[dpotrs]], [[cpotrs]], [[zpotrs]].
interface f77_potrs
!> Original interface for SPOTRS
!> See also: [[mfi_potrs]], [[potrs]].
pure subroutine spotrs(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: b(ldb,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(out) :: info
end subroutine
!> Original interface for DPOTRS
!> See also: [[mfi_potrs]], [[potrs]].
pure subroutine dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: b(ldb,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(out) :: info
end subroutine
!> Original interface for CPOTRS
!> See also: [[mfi_potrs]], [[potrs]].
pure subroutine cpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPOTRS
!> See also: [[mfi_potrs]], [[potrs]].
pure subroutine zpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for POCON.
!> Supports s, d, c, z.
!> See also: [[mfi_pocon]], [[spocon]], [[dpocon]], [[cpocon]], [[zpocon]].
interface f77_pocon
!> Original interface for SPOCON
!> See also: [[mfi_pocon]], [[pocon]].
!> spocon estimates the reciprocal of the condition number (in the
!> 1-norm) of a real(REAL32) Hermitian positive definite matrix using the
!> Cholesky factorization \( A = U^\dagger U \) or \( A = LL^\dagger |) computed by SPOTRF.
!> An estimate is obtained for norm(inv(A)), and the reciprocal of the
!> condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
pure subroutine spocon(uplo, n, a, lda, anorm, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DPOCON
!> See also: [[mfi_pocon]], [[pocon]].
!> dpocon estimates the reciprocal of the condition number (in the
!> 1-norm) of a real(REAL64) Hermitian positive definite matrix using the
!> Cholesky factorization \( A = U^\dagger U \) or \( A = LL^\dagger |) computed by DPOTRF.
!> An estimate is obtained for norm(inv(A)), and the reciprocal of the
!> condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
pure subroutine dpocon(uplo, n, a, lda, anorm, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CPOCON
!> See also: [[mfi_pocon]], [[pocon]].
!> cpocon estimates the reciprocal of the condition number (in the
!> 1-norm) of a complex(REAL32) Hermitian positive definite matrix using the
!> Cholesky factorization \( A = U^\dagger U \) or \( A = LL^\dagger |) computed by CPOTRF.
!> An estimate is obtained for norm(inv(A)), and the reciprocal of the
!> condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
pure subroutine cpocon(uplo, n, a, lda, anorm, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    complex(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPOCON
!> See also: [[mfi_pocon]], [[pocon]].
!> zpocon estimates the reciprocal of the condition number (in the
!> 1-norm) of a complex(REAL64) Hermitian positive definite matrix using the
!> Cholesky factorization \( A = U^\dagger U \) or \( A = LL^\dagger |) computed by ZPOTRF.
!> An estimate is obtained for norm(inv(A)), and the reciprocal of the
!> condition number is computed as RCOND = 1 / (ANORM * norm(inv(A))).
pure subroutine zpocon(uplo, n, a, lda, anorm, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    complex(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for HEEVX.
!> Supports c, z.
!> See also: [[mfi_heevx]], [[cheevx]], [[zheevx]].
interface f77_heevx
!> Original interface for CHEEVX
!> See also: [[mfi_heevx]], [[heevx]].
pure subroutine cheevx(jobz,range,uplo,n,a,lda,vl,vu,il,iu,abstol,m,w,z,ldz,&
                         work,lwork,rwork,iwork,ifail,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: z(ldz, *)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    character, intent(in) :: range
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: lda
    integer, intent(in) :: ldz
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: lwork
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(inout) :: ifail(*)
end subroutine
!> Original interface for ZHEEVX
!> See also: [[mfi_heevx]], [[heevx]].
pure subroutine zheevx(jobz,range,uplo,n,a,lda,vl,vu,il,iu,abstol,m,w,z,ldz,&
                         work,lwork,rwork,iwork,ifail,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: z(ldz, *)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    character, intent(in) :: range
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: lda
    integer, intent(in) :: ldz
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: lwork
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(inout) :: ifail(*)
end subroutine
end interface
!> Generic old style interface for HEEVR.
!> Supports c, z.
!> See also: [[mfi_heevr]], [[cheevr]], [[zheevr]].
interface f77_heevr
!> Original interface for CHEEVR
!> See also: [[mfi_heevr]], [[heevr]].
pure subroutine cheevr(jobz,range,uplo,n,a,lda,vl,vu,il,iu,abstol,m,w,z,ldz,&
                         isuppz,work,lwork,rwork,lrwork,iwork,liwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: z(ldz, *)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    character, intent(in) :: range
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: lda
    integer, intent(in) :: ldz
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: lwork
    integer, intent(in) :: lrwork
    integer, intent(in) :: liwork
    integer, intent(in) :: isuppz(*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(inout) :: iwork(*)
end subroutine
!> Original interface for ZHEEVR
!> See also: [[mfi_heevr]], [[heevr]].
pure subroutine zheevr(jobz,range,uplo,n,a,lda,vl,vu,il,iu,abstol,m,w,z,ldz,&
                         isuppz,work,lwork,rwork,lrwork,iwork,liwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: z(ldz, *)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    character, intent(in) :: range
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: lda
    integer, intent(in) :: ldz
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: lwork
    integer, intent(in) :: lrwork
    integer, intent(in) :: liwork
    integer, intent(in) :: isuppz(*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(inout) :: iwork(*)
end subroutine
end interface
!> Generic old style interface for GELS.
!> Supports s, d, c, z.
!> See also: [[mfi_gels]], [[sgels]], [[dgels]], [[cgels]], [[zgels]].
interface f77_gels
!> Original interface for SGELS
!> See also: [[mfi_gels]], [[gels]].
!> SGELS solves overdetermined or underdetermined systems for GE matrices
pure subroutine sgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGELS
!> See also: [[mfi_gels]], [[gels]].
!> DGELS solves overdetermined or underdetermined systems for GE matrices
pure subroutine dgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGELS
!> See also: [[mfi_gels]], [[gels]].
!> CGELS solves overdetermined or underdetermined systems for GE matrices
pure subroutine cgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGELS
!> See also: [[mfi_gels]], [[gels]].
!> ZGELS solves overdetermined or underdetermined systems for GE matrices
pure subroutine zgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GELST.
!> Supports s, d, c, z.
!> See also: [[mfi_gelst]], [[sgelst]], [[dgelst]], [[cgelst]], [[zgelst]].
interface f77_gelst
!> Original interface for SGELST
!> See also: [[mfi_gelst]], [[gelst]].
!> SGELST solves overdetermined or underdetermined systems for GE matrices
!> using QR or LQ factorization with compact WY representation of Q.
pure subroutine sgelst(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGELST
!> See also: [[mfi_gelst]], [[gelst]].
!> DGELST solves overdetermined or underdetermined systems for GE matrices
!> using QR or LQ factorization with compact WY representation of Q.
pure subroutine dgelst(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGELST
!> See also: [[mfi_gelst]], [[gelst]].
!> CGELST solves overdetermined or underdetermined systems for GE matrices
!> using QR or LQ factorization with compact WY representation of Q.
pure subroutine cgelst(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGELST
!> See also: [[mfi_gelst]], [[gelst]].
!> ZGELST solves overdetermined or underdetermined systems for GE matrices
!> using QR or LQ factorization with compact WY representation of Q.
pure subroutine zgelst(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GETSLS.
!> Supports s, d, c, z.
!> See also: [[mfi_getsls]], [[sgetsls]], [[dgetsls]], [[cgetsls]], [[zgetsls]].
interface f77_getsls
!> Original interface for SGETSLS
!> See also: [[mfi_getsls]], [[getsls]].
!> SGETSLS solves overdetermined or underdetermined systems for GE matrices
pure subroutine sgetsls(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGETSLS
!> See also: [[mfi_getsls]], [[getsls]].
!> DGETSLS solves overdetermined or underdetermined systems for GE matrices
pure subroutine dgetsls(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGETSLS
!> See also: [[mfi_getsls]], [[getsls]].
!> CGETSLS solves overdetermined or underdetermined systems for GE matrices
pure subroutine cgetsls(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGETSLS
!> See also: [[mfi_getsls]], [[getsls]].
!> ZGETSLS solves overdetermined or underdetermined systems for GE matrices
pure subroutine zgetsls(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: nrhs
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GELSD.
!> Supports s, d, c, z.
!> See also: [[mfi_gelsd]], [[sgelsd]], [[dgelsd]], [[cgelsd]], [[zgelsd]].
interface f77_gelsd
!> Original interface for SGELSD
!> See also: [[mfi_gelsd]], [[gelsd]].
!> SGELSD computes the minimum-norm solution to a linear least squares problem for GE matrices
pure subroutine sgelsd(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: rcond
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGELSD
!> See also: [[mfi_gelsd]], [[gelsd]].
!> DGELSD computes the minimum-norm solution to a linear least squares problem for GE matrices
pure subroutine dgelsd(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: rcond
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGELSD
!> See also: [[mfi_gelsd]], [[gelsd]].
!> CGELSD computes the minimum-norm solution to a linear least squares problem for GE matrices
pure subroutine cgelsd(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: rcond
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(out) :: s(*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGELSD
!> See also: [[mfi_gelsd]], [[gelsd]].
!> ZGELSD computes the minimum-norm solution to a linear least squares problem for GE matrices
pure subroutine zgelsd(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: rcond
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(out) :: s(*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GELSS.
!> Supports s, d, c, z.
!> See also: [[mfi_gelss]], [[sgelss]], [[dgelss]], [[cgelss]], [[zgelss]].
interface f77_gelss
!> Original interface for SGELSS
!> See also: [[mfi_gelss]], [[gelss]].
!> SGELSS solves overdetermined or underdetermined systems for GE matrices
pure subroutine sgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: rcond
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGELSS
!> See also: [[mfi_gelss]], [[gelss]].
!> DGELSS solves overdetermined or underdetermined systems for GE matrices
pure subroutine dgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: rcond
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGELSS
!> See also: [[mfi_gelss]], [[gelss]].
!> CGELSS solves overdetermined or underdetermined systems for GE matrices
pure subroutine cgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: rcond
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: s(*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGELSS
!> See also: [[mfi_gelss]], [[gelss]].
!> ZGELSS solves overdetermined or underdetermined systems for GE matrices
pure subroutine zgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: rcond
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: s(*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GELSY.
!> Supports s, d, c, z.
!> See also: [[mfi_gelsy]], [[sgelsy]], [[dgelsy]], [[cgelsy]], [[zgelsy]].
interface f77_gelsy
!> Original interface for SGELSY
!> See also: [[mfi_gelsy]], [[gelsy]].
!> SGELSY solves overdetermined or underdetermined systems for GE matrices
pure subroutine sgelsy(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: rcond
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(inout) :: jpvt(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGELSY
!> See also: [[mfi_gelsy]], [[gelsy]].
!> DGELSY solves overdetermined or underdetermined systems for GE matrices
pure subroutine dgelsy(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: rcond
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(inout) :: jpvt(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGELSY
!> See also: [[mfi_gelsy]], [[gelsy]].
!> CGELSY solves overdetermined or underdetermined systems for GE matrices
pure subroutine cgelsy(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: rcond
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(inout) :: jpvt(*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGELSY
!> See also: [[mfi_gelsy]], [[gelsy]].
!> ZGELSY solves overdetermined or underdetermined systems for GE matrices
pure subroutine zgelsy(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: rcond
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(inout) :: jpvt(*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(out) :: rank
    integer, intent(in) :: n
    integer, intent(in) :: m
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GGLSE.
!> Supports s, d, c, z.
!> See also: [[mfi_gglse]], [[sgglse]], [[dgglse]], [[cgglse]], [[zgglse]].
interface f77_gglse
!> Original interface for SGGLSE
!> See also: [[mfi_gglse]], [[gglse]].
pure subroutine sgglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: c(*)
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: x(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGGLSE
!> See also: [[mfi_gglse]], [[gglse]].
pure subroutine dgglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: c(*)
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: x(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGGLSE
!> See also: [[mfi_gglse]], [[gglse]].
pure subroutine cgglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: c(*)
    complex(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(out) :: x(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGGLSE
!> See also: [[mfi_gglse]], [[gglse]].
pure subroutine zgglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: c(*)
    complex(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(out) :: x(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GGGLM.
!> Supports s, d, c, z.
!> See also: [[mfi_ggglm]], [[sggglm]], [[dggglm]], [[cggglm]], [[zggglm]].
interface f77_ggglm
!> Original interface for SGGGLM
!> See also: [[mfi_ggglm]], [[ggglm]].
pure subroutine sggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: x(*)
    real(REAL32), intent(out) :: y(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGGGLM
!> See also: [[mfi_ggglm]], [[ggglm]].
pure subroutine dggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: x(*)
    real(REAL64), intent(out) :: y(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGGGLM
!> See also: [[mfi_ggglm]], [[ggglm]].
pure subroutine cggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(out) :: x(*)
    complex(REAL32), intent(out) :: y(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGGGLM
!> See also: [[mfi_ggglm]], [[ggglm]].
pure subroutine zggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(out) :: x(*)
    complex(REAL64), intent(out) :: y(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for ORG2R.
!> Supports s, d.
!> See also: [[mfi_org2r]], [[sorg2r]], [[dorg2r]].
interface f77_org2r
!> Original interface for SORG2R
!> See also: [[mfi_org2r]], [[org2r]].
!> This routine generates an \(M \times N \) real(REAL32)
!> matrix \( Q \) with orthonormal columns,
!> which is defined as the first \( N \) columns of a product of \( K \) elementary
!> reflectors of order \( M \).
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:sgeqrf]].
pure subroutine sorg2r(m, n, k, a, lda, tau, work, info)
    import :: REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for DORG2R
!> See also: [[mfi_org2r]], [[org2r]].
!> This routine generates an \(M \times N \) real(REAL64)
!> matrix \( Q \) with orthonormal columns,
!> which is defined as the first \( N \) columns of a product of \( K \) elementary
!> reflectors of order \( M \).
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:dgeqrf]].
pure subroutine dorg2r(m, n, k, a, lda, tau, work, info)
    import :: REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for ORGR2.
!> Supports s, d.
!> See also: [[mfi_orgr2]], [[sorgr2]], [[dorgr2]].
interface f77_orgr2
!> Original interface for SORGR2
!> See also: [[mfi_orgr2]], [[orgr2]].
!> This routine generates an \(M \times N \) real(REAL32)
!> matrix \( Q \) with orthonormal rows,
!> which is defined as the last \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \).
!> \( Q  =  H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:sgerqf]].
pure subroutine sorgr2(m, n, k, a, lda, tau, work, info)
    import :: REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for DORGR2
!> See also: [[mfi_orgr2]], [[orgr2]].
!> This routine generates an \(M \times N \) real(REAL64)
!> matrix \( Q \) with orthonormal rows,
!> which is defined as the last \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \).
!> \( Q  =  H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:dgerqf]].
pure subroutine dorgr2(m, n, k, a, lda, tau, work, info)
    import :: REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for ORM2R.
!> Supports s, d.
!> See also: [[mfi_orm2r]], [[sorm2r]], [[dorm2r]].
interface f77_orm2r
!> Original interface for SORM2R
!> See also: [[mfi_orm2r]], [[orm2r]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1) H(2) \cdots H(k) \)
!> as returned by [[f77_geqrf:sgeqrf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine sorm2r(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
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
    integer, intent(out) :: info
end subroutine
!> Original interface for DORM2R
!> See also: [[mfi_orm2r]], [[orm2r]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1) H(2) \cdots H(k) \)
!> as returned by [[f77_geqrf:dgeqrf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine dorm2r(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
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
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for ORMR2.
!> Supports s, d.
!> See also: [[mfi_ormr2]], [[sormr2]], [[dormr2]].
interface f77_ormr2
!> Original interface for SORMR2
!> See also: [[mfi_ormr2]], [[ormr2]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:sgerqf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine sormr2(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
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
    integer, intent(out) :: info
end subroutine
!> Original interface for DORMR2
!> See also: [[mfi_ormr2]], [[ormr2]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:dgerqf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine dormr2(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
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
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for ORMQR.
!> Supports s, d.
!> See also: [[mfi_ormqr]], [[sormqr]], [[dormqr]].
interface f77_ormqr
!> Original interface for SORMQR
!> See also: [[mfi_ormqr]], [[ormqr]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1) H(2) \cdots H(k) \)
!> as returned by [[f77_geqrf:sgeqrf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine sormqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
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
!> Original interface for DORMQR
!> See also: [[mfi_ormqr]], [[ormqr]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1) H(2) \cdots H(k) \)
!> as returned by [[f77_geqrf:dgeqrf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine dormqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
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
!> Generic old style interface for ORMRQ.
!> Supports s, d.
!> See also: [[mfi_ormrq]], [[sormrq]], [[dormrq]].
interface f77_ormrq
!> Original interface for SORMRQ
!> See also: [[mfi_ormrq]], [[ormrq]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:sgerqf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine sormrq(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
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
!> Original interface for DORMRQ
!> See also: [[mfi_ormrq]], [[ormrq]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:dgerqf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine dormrq(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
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
!> Generic old style interface for ORGQR.
!> Supports s, d.
!> See also: [[mfi_orgqr]], [[sorgqr]], [[dorgqr]].
interface f77_orgqr
!> Original interface for SORGQR
!> See also: [[mfi_orgqr]], [[orgqr]].
!> This routine generates an \(M \times N \) real(REAL32) matrix \( Q \).
!> It has orthonormal columns and is defined as the first \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:sgeqrf]].
pure subroutine sorgqr(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for DORGQR
!> See also: [[mfi_orgqr]], [[orgqr]].
!> This routine generates an \(M \times N \) real(REAL64) matrix \( Q \).
!> It has orthonormal columns and is defined as the first \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:dgeqrf]].
pure subroutine dorgqr(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for ORGLQ.
!> Supports s, d.
!> See also: [[mfi_orglq]], [[sorglq]], [[dorglq]].
interface f77_orglq
!> Original interface for SORGLQ
!> See also: [[mfi_orglq]], [[orglq]].
!> This routine generates an \(M \times N \) real(REAL32) matrix \( Q \).
!> It has orthonormal rows and is defined as the first \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(k)^\dagger . . . H(2)^\dagger H(1)^\dagger \)
!> as returned by [[f77_gelqf:sgelqf]].
pure subroutine sorglq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for DORGLQ
!> See also: [[mfi_orglq]], [[orglq]].
!> This routine generates an \(M \times N \) real(REAL64) matrix \( Q \).
!> It has orthonormal rows and is defined as the first \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(k)^\dagger . . . H(2)^\dagger H(1)^\dagger \)
!> as returned by [[f77_gelqf:dgelqf]].
pure subroutine dorglq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for ORGQL.
!> Supports s, d.
!> See also: [[mfi_orgql]], [[sorgql]], [[dorgql]].
interface f77_orgql
!> Original interface for SORGQL
!> See also: [[mfi_orgql]], [[orgql]].
!> This routine generates an \(M \times N \) real(REAL32) matrix \( Q \).
!> It has orthonormal columns and is defined as the last \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> as returned by [[f77_geqlf:sgeqlf]].
pure subroutine sorgql(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for DORGQL
!> See also: [[mfi_orgql]], [[orgql]].
!> This routine generates an \(M \times N \) real(REAL64) matrix \( Q \).
!> It has orthonormal columns and is defined as the last \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> as returned by [[f77_geqlf:dgeqlf]].
pure subroutine dorgql(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for ORGRQ.
!> Supports s, d.
!> See also: [[mfi_orgrq]], [[sorgrq]], [[dorgrq]].
interface f77_orgrq
!> Original interface for SORGRQ
!> See also: [[mfi_orgrq]], [[orgrq]].
!> This routine generates an \(M \times N \) real(REAL32) matrix \( Q \).
!> It has orthonormal rows and is defined as the last \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(1)^\dagger H(2)^\dagger . . . H(k)^\dagger \)
!> as returned by [[f77_gerqf:sgerqf]].
pure subroutine sorgrq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for DORGRQ
!> See also: [[mfi_orgrq]], [[orgrq]].
!> This routine generates an \(M \times N \) real(REAL64) matrix \( Q \).
!> It has orthonormal rows and is defined as the last \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(1)^\dagger H(2)^\dagger . . . H(k)^\dagger \)
!> as returned by [[f77_gerqf:dgerqf]].
pure subroutine dorgrq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNG2R.
!> Supports c, z.
!> See also: [[mfi_ung2r]], [[cung2r]], [[zung2r]].
interface f77_ung2r
!> Original interface for CUNG2R
!> See also: [[mfi_ung2r]], [[ung2r]].
!> This routine generates an \(M \times N \) complex(REAL32)
!> matrix \( Q \) with orthonormal columns,
!> which is defined as the first \( N \) columns of a product of \( K \) elementary
!> reflectors of order \( M \).
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:cgeqrf]].
pure subroutine cung2r(m, n, k, a, lda, tau, work, info)
    import :: REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNG2R
!> See also: [[mfi_ung2r]], [[ung2r]].
!> This routine generates an \(M \times N \) complex(REAL64)
!> matrix \( Q \) with orthonormal columns,
!> which is defined as the first \( N \) columns of a product of \( K \) elementary
!> reflectors of order \( M \).
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:zgeqrf]].
pure subroutine zung2r(m, n, k, a, lda, tau, work, info)
    import :: REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNGR2.
!> Supports c, z.
!> See also: [[mfi_ungr2]], [[cungr2]], [[zungr2]].
interface f77_ungr2
!> Original interface for CUNGR2
!> See also: [[mfi_ungr2]], [[ungr2]].
!> This routine generates an \(M \times N \) complex(REAL32)
!> matrix \( Q \) with orthonormal rows,
!> which is defined as the last \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \).
!> \( Q  =  H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:cgerqf]].
pure subroutine cungr2(m, n, k, a, lda, tau, work, info)
    import :: REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNGR2
!> See also: [[mfi_ungr2]], [[ungr2]].
!> This routine generates an \(M \times N \) complex(REAL64)
!> matrix \( Q \) with orthonormal rows,
!> which is defined as the last \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \).
!> \( Q  =  H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:zgerqf]].
pure subroutine zungr2(m, n, k, a, lda, tau, work, info)
    import :: REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNM2R.
!> Supports c, z.
!> See also: [[mfi_unm2r]], [[cunm2r]], [[zunm2r]].
interface f77_unm2r
!> Original interface for CUNM2R
!> See also: [[mfi_unm2r]], [[unm2r]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1) H(2) \cdots H(k) \)
!> as returned by [[f77_geqrf:cgeqrf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine cunm2r(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
    import :: REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNM2R
!> See also: [[mfi_unm2r]], [[unm2r]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1) H(2) \cdots H(k) \)
!> as returned by [[f77_geqrf:zgeqrf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine zunm2r(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
    import :: REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNMR2.
!> Supports c, z.
!> See also: [[mfi_unmr2]], [[cunmr2]], [[zunmr2]].
interface f77_unmr2
!> Original interface for CUNMR2
!> See also: [[mfi_unmr2]], [[unmr2]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:cgerqf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine cunmr2(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
    import :: REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNMR2
!> See also: [[mfi_unmr2]], [[unmr2]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:zgerqf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine zunmr2(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
    import :: REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNMQR.
!> Supports c, z.
!> See also: [[mfi_unmqr]], [[cunmqr]], [[zunmqr]].
interface f77_unmqr
!> Original interface for CUNMQR
!> See also: [[mfi_unmqr]], [[unmqr]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1) H(2) \cdots H(k) \)
!> as returned by [[f77_geqrf:cgeqrf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine cunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNMQR
!> See also: [[mfi_unmqr]], [[unmqr]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1) H(2) \cdots H(k) \)
!> as returned by [[f77_geqrf:zgeqrf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNMRQ.
!> Supports c, z.
!> See also: [[mfi_unmrq]], [[cunmrq]], [[zunmrq]].
interface f77_unmrq
!> Original interface for CUNMRQ
!> See also: [[mfi_unmrq]], [[unmrq]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:cgerqf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine cunmrq(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNMRQ
!> See also: [[mfi_unmrq]], [[unmrq]].
!> This routine overwrites the general complex \(M \times N\) matrix \( C \) with
!>```fortran
!>                 SIDE = 'L'     SIDE = 'R'
!> TRANS = 'N':      Q * C          C * Q
!> TRANS = 'C':      Q**H * C       C * Q**H
!>```
!> where Q is a complex unitary matrix defined as the product of k
!> elementary reflectors
!>
!> \( Q = H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:zgerqf]].
!> \( Q \) is of order \( M \) if `SIDE = 'L'`
!> and of order \( N \) if `SIDE = 'R'`.
pure subroutine zunmrq(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNGQR.
!> Supports c, z.
!> See also: [[mfi_ungqr]], [[cungqr]], [[zungqr]].
interface f77_ungqr
!> Original interface for CUNGQR
!> See also: [[mfi_ungqr]], [[ungqr]].
!> This routine generates an \(M \times N \) complex(REAL32) matrix \( Q \).
!> It has orthonormal columns and is defined as the first \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:cgeqrf]].
pure subroutine cungqr(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNGQR
!> See also: [[mfi_ungqr]], [[ungqr]].
!> This routine generates an \(M \times N \) complex(REAL64) matrix \( Q \).
!> It has orthonormal columns and is defined as the first \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:zgeqrf]].
pure subroutine zungqr(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNGLQ.
!> Supports c, z.
!> See also: [[mfi_unglq]], [[cunglq]], [[zunglq]].
interface f77_unglq
!> Original interface for CUNGLQ
!> See also: [[mfi_unglq]], [[unglq]].
!> This routine generates an \(M \times N \) complex(REAL32) matrix \( Q \).
!> It has orthonormal rows and is defined as the first \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(k)^\dagger . . . H(2)^\dagger H(1)^\dagger \)
!> as returned by [[f77_gelqf:cgelqf]].
pure subroutine cunglq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNGLQ
!> See also: [[mfi_unglq]], [[unglq]].
!> This routine generates an \(M \times N \) complex(REAL64) matrix \( Q \).
!> It has orthonormal rows and is defined as the first \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(k)^\dagger . . . H(2)^\dagger H(1)^\dagger \)
!> as returned by [[f77_gelqf:zgelqf]].
pure subroutine zunglq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNGQL.
!> Supports c, z.
!> See also: [[mfi_ungql]], [[cungql]], [[zungql]].
interface f77_ungql
!> Original interface for CUNGQL
!> See also: [[mfi_ungql]], [[ungql]].
!> This routine generates an \(M \times N \) complex(REAL32) matrix \( Q \).
!> It has orthonormal columns and is defined as the last \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> as returned by [[f77_geqlf:cgeqlf]].
pure subroutine cungql(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNGQL
!> See also: [[mfi_ungql]], [[ungql]].
!> This routine generates an \(M \times N \) complex(REAL64) matrix \( Q \).
!> It has orthonormal columns and is defined as the last \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> as returned by [[f77_geqlf:zgeqlf]].
pure subroutine zungql(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for UNGRQ.
!> Supports c, z.
!> See also: [[mfi_ungrq]], [[cungrq]], [[zungrq]].
interface f77_ungrq
!> Original interface for CUNGRQ
!> See also: [[mfi_ungrq]], [[ungrq]].
!> This routine generates an \(M \times N \) complex(REAL32) matrix \( Q \).
!> It has orthonormal rows and is defined as the last \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(1)^\dagger H(2)^\dagger . . . H(k)^\dagger \)
!> as returned by [[f77_gerqf:cgerqf]].
pure subroutine cungrq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNGRQ
!> See also: [[mfi_ungrq]], [[ungrq]].
!> This routine generates an \(M \times N \) complex(REAL64) matrix \( Q \).
!> It has orthonormal rows and is defined as the last \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(1)^\dagger H(2)^\dagger . . . H(k)^\dagger \)
!> as returned by [[f77_gerqf:zgerqf]].
pure subroutine zungrq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for LARTG.
!> Supports s, d, c, z.
!> See also: [[mfi_lartg]], [[slartg]], [[dlartg]], [[clartg]], [[zlartg]].
interface f77_lartg
!> Original interface for SLARTG
!> See also: [[mfi_lartg]], [[lartg]].
pure subroutine slartg(f, g, c, s, r)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(wp), intent(inout) :: c
    real(REAL32), intent(inout) :: f
    real(REAL32), intent(inout) :: g
    real(REAL32), intent(inout) :: r
    real(REAL32), intent(inout) :: s
end subroutine
!> Original interface for DLARTG
!> See also: [[mfi_lartg]], [[lartg]].
pure subroutine dlartg(f, g, c, s, r)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(wp), intent(inout) :: c
    real(REAL64), intent(inout) :: f
    real(REAL64), intent(inout) :: g
    real(REAL64), intent(inout) :: r
    real(REAL64), intent(inout) :: s
end subroutine
!> Original interface for CLARTG
!> See also: [[mfi_lartg]], [[lartg]].
pure subroutine clartg(f, g, c, s, r)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(wp), intent(inout) :: c
    complex(REAL32), intent(inout) :: f
    complex(REAL32), intent(inout) :: g
    complex(REAL32), intent(inout) :: r
    complex(REAL32), intent(inout) :: s
end subroutine
!> Original interface for ZLARTG
!> See also: [[mfi_lartg]], [[lartg]].
pure subroutine zlartg(f, g, c, s, r)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(wp), intent(inout) :: c
    complex(REAL64), intent(inout) :: f
    complex(REAL64), intent(inout) :: g
    complex(REAL64), intent(inout) :: r
    complex(REAL64), intent(inout) :: s
end subroutine
end interface
!> Generic old style interface for TRTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_trtrs]], [[strtrs]], [[dtrtrs]], [[ctrtrs]], [[ztrtrs]].
interface f77_trtrs
!> Original interface for STRTRS
!> See also: [[mfi_trtrs]], [[trtrs]].
!> STRTRS solves a triangular system of the form
!>
!>     A * X = B  or  A**T * X = B  or  A**H * X = B,
!>
!> where A is a triangular matrix of order N, and B is an N-by-NRHS matrix.
!> The transpose or conjugate-transpose is selected via `trans`.
!>
!> A is assumed to be either upper or lower triangular as specified by `uplo`,
!> and may be unit or non-unit diagonal as specified by `diag`.
pure subroutine strtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(out) :: info
end subroutine
!> Original interface for DTRTRS
!> See also: [[mfi_trtrs]], [[trtrs]].
!> DTRTRS solves a triangular system of the form
!>
!>     A * X = B  or  A**T * X = B  or  A**H * X = B,
!>
!> where A is a triangular matrix of order N, and B is an N-by-NRHS matrix.
!> The transpose or conjugate-transpose is selected via `trans`.
!>
!> A is assumed to be either upper or lower triangular as specified by `uplo`,
!> and may be unit or non-unit diagonal as specified by `diag`.
pure subroutine dtrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(out) :: info
end subroutine
!> Original interface for CTRTRS
!> See also: [[mfi_trtrs]], [[trtrs]].
!> CTRTRS solves a triangular system of the form
!>
!>     A * X = B  or  A**T * X = B  or  A**H * X = B,
!>
!> where A is a triangular matrix of order N, and B is an N-by-NRHS matrix.
!> The transpose or conjugate-transpose is selected via `trans`.
!>
!> A is assumed to be either upper or lower triangular as specified by `uplo`,
!> and may be unit or non-unit diagonal as specified by `diag`.
pure subroutine ctrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(out) :: info
end subroutine
!> Original interface for ZTRTRS
!> See also: [[mfi_trtrs]], [[trtrs]].
!> ZTRTRS solves a triangular system of the form
!>
!>     A * X = B  or  A**T * X = B  or  A**H * X = B,
!>
!> where A is a triangular matrix of order N, and B is an N-by-NRHS matrix.
!> The transpose or conjugate-transpose is selected via `trans`.
!>
!> A is assumed to be either upper or lower triangular as specified by `uplo`,
!> and may be unit or non-unit diagonal as specified by `diag`.
pure subroutine ztrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for TRCON.
!> Supports s, d, c, z.
!> See also: [[mfi_trcon]], [[strcon]], [[dtrcon]], [[ctrcon]], [[ztrcon]].
interface f77_trcon
!> Original interface for STRCON
!> See also: [[mfi_trcon]], [[trcon]].
!> STRCON estimates the reciprocal of the condition number of a
!> triangular matrix.
pure subroutine strcon(norm, uplo, diag, n, a, lda, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DTRCON
!> See also: [[mfi_trcon]], [[trcon]].
!> DTRCON estimates the reciprocal of the condition number of a
!> triangular matrix.
pure subroutine dtrcon(norm, uplo, diag, n, a, lda, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CTRCON
!> See also: [[mfi_trcon]], [[trcon]].
!> CTRCON estimates the reciprocal of the condition number of a
!> triangular matrix.
pure subroutine ctrcon(norm, uplo, diag, n, a, lda, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZTRCON
!> See also: [[mfi_trcon]], [[trcon]].
!> ZTRCON estimates the reciprocal of the condition number of a
!> triangular matrix.
pure subroutine ztrcon(norm, uplo, diag, n, a, lda, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
!> Generic old style interface for TRTRI.
!> Supports s, d, c, z.
!> See also: [[mfi_trtri]], [[strtri]], [[dtrtri]], [[ctrtri]], [[ztrtri]].
interface f77_trtri
!> Original interface for STRTRI
!> See also: [[mfi_trtri]], [[trtri]].
!> STRTRI computes the inverse of a triangular matrix.
pure subroutine strtri(uplo, diag, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DTRTRI
!> See also: [[mfi_trtri]], [[trtri]].
!> DTRTRI computes the inverse of a triangular matrix.
pure subroutine dtrtri(uplo, diag, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CTRTRI
!> See also: [[mfi_trtri]], [[trtri]].
!> CTRTRI computes the inverse of a triangular matrix.
pure subroutine ctrtri(uplo, diag, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZTRTRI
!> See also: [[mfi_trtri]], [[trtri]].
!> ZTRTRI computes the inverse of a triangular matrix.
pure subroutine ztrtri(uplo, diag, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
!> Generic old style interface for TRTI2.
!> Supports s, d, c, z.
!> See also: [[mfi_trti2]], [[strti2]], [[dtrti2]], [[ctrti2]], [[ztrti2]].
interface f77_trti2
!> Original interface for STRTI2
!> See also: [[mfi_trti2]], [[trti2]].
!> STRTI2 computes the inverse of a triangular matrix.
pure subroutine strti2(uplo, diag, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DTRTI2
!> See also: [[mfi_trti2]], [[trti2]].
!> DTRTI2 computes the inverse of a triangular matrix.
pure subroutine dtrti2(uplo, diag, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CTRTI2
!> See also: [[mfi_trti2]], [[trti2]].
!> CTRTI2 computes the inverse of a triangular matrix.
pure subroutine ctrti2(uplo, diag, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZTRTI2
!> See also: [[mfi_trti2]], [[trti2]].
!> ZTRTI2 computes the inverse of a triangular matrix.
pure subroutine ztrti2(uplo, diag, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
!> Generic old style interface for SYTRF.
!> Supports s, d.
!> See also: [[mfi_sytrf]], [[ssytrf]], [[dsytrf]].
interface f77_sytrf
!> Original interface for SSYTRF
!> See also: [[mfi_sytrf]], [[sytrf]].
!> SSYTRF computes the factorization of a real symmetric matrix A
!> using the Bunch-Kaufman diagonal pivoting method. The form of the
!> factorization is A = U*D*U**T or A = L*D*L**T, where U (or L) is a
!> product of permutation and unit upper (lower) triangular matrices,
!> and D is block diagonal with 1-by-1 and 2-by-2 diagonal blocks.
pure subroutine ssytrf(uplo, n, a, lda, ipiv, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(out) :: ipiv(*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DSYTRF
!> See also: [[mfi_sytrf]], [[sytrf]].
!> DSYTRF computes the factorization of a real symmetric matrix A
!> using the Bunch-Kaufman diagonal pivoting method. The form of the
!> factorization is A = U*D*U**T or A = L*D*L**T, where U (or L) is a
!> product of permutation and unit upper (lower) triangular matrices,
!> and D is block diagonal with 1-by-1 and 2-by-2 diagonal blocks.
pure subroutine dsytrf(uplo, n, a, lda, ipiv, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    character, intent(in) :: uplo
    integer, intent(out) :: ipiv(*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for GECON.
!> Supports s, d, c, z.
!> See also: [[mfi_gecon]], [[sgecon]], [[dgecon]], [[cgecon]], [[zgecon]].
interface f77_gecon
!> Original interface for SGECON
!> See also: [[mfi_gecon]], [[gecon]].
!> SGECON estimates the reciprocal of the condition number of a
!> general matrix, using the LU factorization computed by ?getrf.
pure subroutine sgecon(norm, n, a, lda, anorm, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGECON
!> See also: [[mfi_gecon]], [[gecon]].
!> DGECON estimates the reciprocal of the condition number of a
!> general matrix, using the LU factorization computed by ?getrf.
pure subroutine dgecon(norm, n, a, lda, anorm, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGECON
!> See also: [[mfi_gecon]], [[gecon]].
!> CGECON estimates the reciprocal of the condition number of a
!> general matrix, using the LU factorization computed by ?getrf.
pure subroutine cgecon(norm, n, a, lda, anorm, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGECON
!> See also: [[mfi_gecon]], [[gecon]].
!> ZGECON estimates the reciprocal of the condition number of a
!> general matrix, using the LU factorization computed by ?getrf.
pure subroutine zgecon(norm, n, a, lda, anorm, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
!> Generic old style interface for GESV.
!> Supports s, d, c, z.
!> See also: [[mfi_gesv]], [[sgesv]], [[dgesv]], [[cgesv]], [[zgesv]].
interface f77_gesv
!> Original interface for SGESV
!> See also: [[mfi_gesv]], [[gesv]].
pure subroutine sgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
    import :: REAL32
    integer, intent(in) :: n, nrhs, lda, ldb
    real(REAL32), intent(inout) :: a(lda,*), b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DGESV
!> See also: [[mfi_gesv]], [[gesv]].
pure subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
    import :: REAL64
    integer, intent(in) :: n, nrhs, lda, ldb
    real(REAL64), intent(inout) :: a(lda,*), b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CGESV
!> See also: [[mfi_gesv]], [[gesv]].
pure subroutine cgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
    import :: REAL32
    integer, intent(in) :: n, nrhs, lda, ldb
    complex(REAL32), intent(inout) :: a(lda,*), b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZGESV
!> See also: [[mfi_gesv]], [[gesv]].
pure subroutine zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
    import :: REAL64
    integer, intent(in) :: n, nrhs, lda, ldb
    complex(REAL64), intent(inout) :: a(lda,*), b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
end subroutine
end interface
!> Generic old style interface for GTSV.
!> Supports s, d, c, z.
!> See also: [[mfi_gtsv]], [[sgtsv]], [[dgtsv]], [[cgtsv]], [[zgtsv]].
interface f77_gtsv
!> Original interface for SGTSV
!> See also: [[mfi_gtsv]], [[gtsv]].
!> SGTSV solves a tridiagonal system of linear equations
!> \( A X = B \).
pure subroutine sgtsv(n, nrhs, dl, d, du, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: dl(*)
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: du(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DGTSV
!> See also: [[mfi_gtsv]], [[gtsv]].
!> DGTSV solves a tridiagonal system of linear equations
!> \( A X = B \).
pure subroutine dgtsv(n, nrhs, dl, d, du, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: dl(*)
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: du(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CGTSV
!> See also: [[mfi_gtsv]], [[gtsv]].
!> CGTSV solves a tridiagonal system of linear equations
!> \( A X = B \).
pure subroutine cgtsv(n, nrhs, dl, d, du, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: dl(*)
    complex(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(inout) :: du(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZGTSV
!> See also: [[mfi_gtsv]], [[gtsv]].
!> ZGTSV solves a tridiagonal system of linear equations
!> \( A X = B \).
pure subroutine zgtsv(n, nrhs, dl, d, du, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: dl(*)
    complex(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(inout) :: du(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for GTTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_gttrf]], [[sgttrf]], [[dgttrf]], [[cgttrf]], [[zgttrf]].
interface f77_gttrf
!> Original interface for SGTTRF
!> See also: [[mfi_gttrf]], [[gttrf]].
!> SGTTRF computes an LU factorization of a general tridiagonal
!> matrix using partial pivoting.
pure subroutine sgttrf(n, dl, d, du, du2, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: dl(*)
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: du(*)
    real(REAL32), intent(out) :: du2(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DGTTRF
!> See also: [[mfi_gttrf]], [[gttrf]].
!> DGTTRF computes an LU factorization of a general tridiagonal
!> matrix using partial pivoting.
pure subroutine dgttrf(n, dl, d, du, du2, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: dl(*)
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: du(*)
    real(REAL64), intent(out) :: du2(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CGTTRF
!> See also: [[mfi_gttrf]], [[gttrf]].
!> CGTTRF computes an LU factorization of a general tridiagonal
!> matrix using partial pivoting.
pure subroutine cgttrf(n, dl, d, du, du2, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: dl(*)
    complex(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(inout) :: du(*)
    complex(REAL32), intent(out) :: du2(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZGTTRF
!> See also: [[mfi_gttrf]], [[gttrf]].
!> ZGTTRF computes an LU factorization of a general tridiagonal
!> matrix using partial pivoting.
pure subroutine zgttrf(n, dl, d, du, du2, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: dl(*)
    complex(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(inout) :: du(*)
    complex(REAL64), intent(out) :: du2(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
!> Generic old style interface for GTTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_gttrs]], [[sgttrs]], [[dgttrs]], [[cgttrs]], [[zgttrs]].
interface f77_gttrs
!> Original interface for SGTTRS
!> See also: [[mfi_gttrs]], [[gttrs]].
!> SGTTRS solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine sgttrs(trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    real(REAL32), intent(in) :: dl(*)
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: du(*)
    real(REAL32), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DGTTRS
!> See also: [[mfi_gttrs]], [[gttrs]].
!> DGTTRS solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine dgttrs(trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    real(REAL64), intent(in) :: dl(*)
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: du(*)
    real(REAL64), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CGTTRS
!> See also: [[mfi_gttrs]], [[gttrs]].
!> CGTTRS solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine cgttrs(trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    complex(REAL32), intent(in) :: dl(*)
    complex(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: du(*)
    complex(REAL32), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZGTTRS
!> See also: [[mfi_gttrs]], [[gttrs]].
!> ZGTTRS solves a tridiagonal system using the LU factorization
!> computed by ?gttrf.
pure subroutine zgttrs(trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    complex(REAL64), intent(in) :: dl(*)
    complex(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: du(*)
    complex(REAL64), intent(in) :: du2(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for HESV.
!> Supports c, z.
!> See also: [[mfi_hesv]], [[chesv]], [[zhesv]].
interface f77_hesv
!> Original interface for CHESV
!> See also: [[mfi_hesv]], [[hesv]].
!> CHESV computes the solution to a system of linear equations
!> \( A X = B \), where A is a Hermitian indefinite matrix.
pure subroutine chesv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZHESV
!> See also: [[mfi_hesv]], [[hesv]].
!> ZHESV computes the solution to a system of linear equations
!> \( A X = B \), where A is a Hermitian indefinite matrix.
pure subroutine zhesv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for POSV.
!> Supports s, d, c, z.
!> See also: [[mfi_posv]], [[sposv]], [[dposv]], [[cposv]], [[zposv]].
interface f77_posv
!> Original interface for SPOSV
!> See also: [[mfi_posv]], [[posv]].
!> SPOSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric/Hermitian positive definite matrix.
pure subroutine sposv(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPOSV
!> See also: [[mfi_posv]], [[posv]].
!> DPOSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric/Hermitian positive definite matrix.
pure subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPOSV
!> See also: [[mfi_posv]], [[posv]].
!> CPOSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric/Hermitian positive definite matrix.
pure subroutine cposv(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPOSV
!> See also: [[mfi_posv]], [[posv]].
!> ZPOSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric/Hermitian positive definite matrix.
pure subroutine zposv(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for PPSV.
!> Supports s, d, c, z.
!> See also: [[mfi_ppsv]], [[sppsv]], [[dppsv]], [[cppsv]], [[zppsv]].
interface f77_ppsv
!> Original interface for SPPSV
!> See also: [[mfi_ppsv]], [[ppsv]].
!> SPPSV solves a positive definite system of linear equations
!> in packed storage.
pure subroutine sppsv(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPPSV
!> See also: [[mfi_ppsv]], [[ppsv]].
!> DPPSV solves a positive definite system of linear equations
!> in packed storage.
pure subroutine dppsv(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPPSV
!> See also: [[mfi_ppsv]], [[ppsv]].
!> CPPSV solves a positive definite system of linear equations
!> in packed storage.
pure subroutine cppsv(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPPSV
!> See also: [[mfi_ppsv]], [[ppsv]].
!> ZPPSV solves a positive definite system of linear equations
!> in packed storage.
pure subroutine zppsv(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for SPSV.
!> Supports s, d, c, z.
!> See also: [[mfi_spsv]], [[sspsv]], [[dspsv]], [[cspsv]], [[zspsv]].
interface f77_spsv
!> Original interface for SSPSV
!> See also: [[mfi_spsv]], [[spsv]].
!> SSPSV solves a symmetric indefinite system of linear equations
!> in packed storage.
pure subroutine sspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DSPSV
!> See also: [[mfi_spsv]], [[spsv]].
!> DSPSV solves a symmetric indefinite system of linear equations
!> in packed storage.
pure subroutine dspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CSPSV
!> See also: [[mfi_spsv]], [[spsv]].
!> CSPSV solves a symmetric indefinite system of linear equations
!> in packed storage.
pure subroutine cspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZSPSV
!> See also: [[mfi_spsv]], [[spsv]].
!> ZSPSV solves a symmetric indefinite system of linear equations
!> in packed storage.
pure subroutine zspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for PTSV.
!> Supports s, d, c, z.
!> See also: [[mfi_ptsv]], [[sptsv]], [[dptsv]], [[cptsv]], [[zptsv]].
interface f77_ptsv
!> Original interface for SPTSV
!> See also: [[mfi_ptsv]], [[ptsv]].
!> SPTSV solves a tridiagonal system of linear equations
!> \( A X = B \) with a positive definite matrix A.
pure subroutine sptsv(n, nrhs, d, e, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPTSV
!> See also: [[mfi_ptsv]], [[ptsv]].
!> DPTSV solves a tridiagonal system of linear equations
!> \( A X = B \) with a positive definite matrix A.
pure subroutine dptsv(n, nrhs, d, e, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPTSV
!> See also: [[mfi_ptsv]], [[ptsv]].
!> CPTSV solves a tridiagonal system of linear equations
!> \( A X = B \) with a positive definite matrix A.
pure subroutine cptsv(n, nrhs, d, e, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(inout) :: e(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPTSV
!> See also: [[mfi_ptsv]], [[ptsv]].
!> ZPTSV solves a tridiagonal system of linear equations
!> \( A X = B \) with a positive definite matrix A.
pure subroutine zptsv(n, nrhs, d, e, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(inout) :: e(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for PTTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_pttrf]], [[spttrf]], [[dpttrf]], [[cpttrf]], [[zpttrf]].
interface f77_pttrf
!> Original interface for SPTTRF
!> See also: [[mfi_pttrf]], [[pttrf]].
!> SPTTRF computes the Cholesky factorization of a positive
!> definite tridiagonal matrix.
pure subroutine spttrf(n, d, e, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DPTTRF
!> See also: [[mfi_pttrf]], [[pttrf]].
!> DPTTRF computes the Cholesky factorization of a positive
!> definite tridiagonal matrix.
pure subroutine dpttrf(n, d, e, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CPTTRF
!> See also: [[mfi_pttrf]], [[pttrf]].
!> CPTTRF computes the Cholesky factorization of a positive
!> definite tridiagonal matrix.
pure subroutine cpttrf(n, d, e, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZPTTRF
!> See also: [[mfi_pttrf]], [[pttrf]].
!> ZPTTRF computes the Cholesky factorization of a positive
!> definite tridiagonal matrix.
pure subroutine zpttrf(n, d, e, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
!> Generic old style interface for PTTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_pttrs]], [[spttrs]], [[dpttrs]], [[cpttrs]], [[zpttrs]].
interface f77_pttrs
!> Original interface for SPTTRS
!> See also: [[mfi_pttrs]], [[pttrs]].
!> SPTTRS solves a tridiagonal system using the Cholesky factors
!> computed by ?pttrf.
pure subroutine spttrs(n, nrhs, d, e, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: e(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPTTRS
!> See also: [[mfi_pttrs]], [[pttrs]].
!> DPTTRS solves a tridiagonal system using the Cholesky factors
!> computed by ?pttrf.
pure subroutine dpttrs(n, nrhs, d, e, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: e(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPTTRS
!> See also: [[mfi_pttrs]], [[pttrs]].
!> CPTTRS solves a tridiagonal system using the Cholesky factors
!> computed by ?pttrf.
pure subroutine cpttrs(uplo, n, nrhs, d, e, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: e(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    character, intent(in) :: uplo
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPTTRS
!> See also: [[mfi_pttrs]], [[pttrs]].
!> ZPTTRS solves a tridiagonal system using the Cholesky factors
!> computed by ?pttrf.
pure subroutine zpttrs(uplo, n, nrhs, d, e, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: e(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    character, intent(in) :: uplo
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
!> Generic old style interface for SYSV.
!> Supports s, d, c, z.
!> See also: [[mfi_sysv]], [[ssysv]], [[dsysv]], [[csysv]], [[zsysv]].
interface f77_sysv
!> Original interface for SSYSV
!> See also: [[mfi_sysv]], [[sysv]].
!> SSYSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric indefinite matrix.
pure subroutine ssysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DSYSV
!> See also: [[mfi_sysv]], [[sysv]].
!> DSYSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric indefinite matrix.
pure subroutine dsysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CSYSV
!> See also: [[mfi_sysv]], [[sysv]].
!> CSYSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric indefinite matrix.
pure subroutine csysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZSYSV
!> See also: [[mfi_sysv]], [[sysv]].
!> ZSYSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric indefinite matrix.
pure subroutine zsysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for STEV.
!> Supports s, d.
!> See also: [[mfi_stev]], [[sstev]], [[dstev]].
interface f77_stev
!> Original interface for SSTEV
!> See also: [[mfi_stev]], [[stev]].
!> SSTEV computes all eigenvalues and, optionally, eigenvectors
!> of a real symmetric tridiagonal matrix.
pure subroutine sstev(jobz, n, d, e, z, ldz, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for DSTEV
!> See also: [[mfi_stev]], [[stev]].
!> DSTEV computes all eigenvalues and, optionally, eigenvectors
!> of a real symmetric tridiagonal matrix.
pure subroutine dstev(jobz, n, d, e, z, ldz, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
end interface
!> Generic old style interface for SYEV.
!> Supports s, d.
!> See also: [[mfi_syev]], [[ssyev]], [[dsyev]].
interface f77_syev
!> Original interface for SSYEV
!> See also: [[mfi_syev]], [[syev]].
!> SSYEV computes all eigenvalues and, optionally, eigenvectors of a symmetric matrix.
pure subroutine ssyev(jobz, uplo, n, a, lda, w, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DSYEV
!> See also: [[mfi_syev]], [[syev]].
!> DSYEV computes all eigenvalues and, optionally, eigenvectors of a symmetric matrix.
pure subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for HEEV.
!> Supports c, z.
!> See also: [[mfi_heev]], [[cheev]], [[zheev]].
interface f77_heev
!> Original interface for CHEEV
!> See also: [[mfi_heev]], [[heev]].
!> CHEEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian matrix.
pure subroutine cheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZHEEV
!> See also: [[mfi_heev]], [[heev]].
!> ZHEEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian matrix.
pure subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
!> Generic old style interface for SBEV.
!> Supports s, d.
!> See also: [[mfi_sbev]], [[ssbev]], [[dsbev]].
interface f77_sbev
!> Original interface for SSBEV
!> See also: [[mfi_sbev]], [[sbev]].
!> SSBEV computes all eigenvalues and, optionally, eigenvectors of a symmetric band matrix.
pure subroutine ssbev(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
end subroutine
!> Original interface for DSBEV
!> See also: [[mfi_sbev]], [[sbev]].
!> DSBEV computes all eigenvalues and, optionally, eigenvectors of a symmetric band matrix.
pure subroutine dsbev(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
end subroutine
end interface
!> Generic old style interface for HBEV.
!> Supports c, z.
!> See also: [[mfi_hbev]], [[chbev]], [[zhbev]].
interface f77_hbev
!> Original interface for CHBEV
!> See also: [[mfi_hbev]], [[hbev]].
!> CHBEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian band matrix.
pure subroutine chbev(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
end subroutine
!> Original interface for ZHBEV
!> See also: [[mfi_hbev]], [[hbev]].
!> ZHBEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian band matrix.
pure subroutine zhbev(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
end subroutine
end interface
!> Generic old style interface for SPEV.
!> Supports s, d.
!> See also: [[mfi_spev]], [[sspev]], [[dspev]].
interface f77_spev
!> Original interface for SSPEV
!> See also: [[mfi_spev]], [[spev]].
!> SSPEV computes all eigenvalues and, optionally, eigenvectors of a symmetric packed matrix.
pure subroutine sspev(jobz, uplo, n, ap, w, z, ldz, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for DSPEV
!> See also: [[mfi_spev]], [[spev]].
!> DSPEV computes all eigenvalues and, optionally, eigenvectors of a symmetric packed matrix.
pure subroutine dspev(jobz, uplo, n, ap, w, z, ldz, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
end interface
!> Generic old style interface for HPEV.
!> Supports c, z.
!> See also: [[mfi_hpev]], [[chpev]], [[zhpev]].
interface f77_hpev
!> Original interface for CHPEV
!> See also: [[mfi_hpev]], [[hpev]].
!> CHPEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian packed matrix.
pure subroutine chpev(jobz, uplo, n, ap, w, z, ldz, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for ZHPEV
!> See also: [[mfi_hpev]], [[hpev]].
!> ZHPEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian packed matrix.
pure subroutine zhpev(jobz, uplo, n, ap, w, z, ldz, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
end interface

    interface f77_xerbla
        pure subroutine xerbla(name,info)
            character(*), intent(in) :: name
            integer, intent(in) :: info
        end subroutine
    end interface f77_xerbla

end module

