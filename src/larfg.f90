module mfi_lapack_larfg
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LARFG.
!> Supports s, d, c, z.
!> See also:
!> [[f77_larfg:slarfg]], [[f77_larfg:dlarfg]], [[f77_larfg:clarfg]], [[f77_larfg:zlarfg]].
interface mfi_larfg
    module procedure :: mfi_slarfg
    module procedure :: mfi_dlarfg
    module procedure :: mfi_clarfg
    module procedure :: mfi_zlarfg
end interface

contains

!> Modern interface for [[f77_larfg:f77_larfg]].
!> See also: [[mfi_larfg]], [[f77_larfg]].
!> Generates the elementary Householder reflector
!> \( H = I - \tau (1, v)^T (1, v) \) ( \( (1, v)^H \) for complex types)
!> such that \( H (\alpha, x)^T = (\beta, 0)^T \) for real types and
!> \( H^H (\alpha, x)^T = (\beta, 0)^T \) for complex ones. `alpha` and `x`
!> are overwritten and `tau` receives the reflector scalar.
!>
!> The vector length is `n = size(x) + 1` and `incx` is 1. For `n = 1`
!> (empty `x`) LAPACK returns `tau = 0` and leaves `alpha` unchanged.
pure subroutine mfi_slarfg(alpha, x, tau)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: alpha
    real(REAL32), intent(inout) :: x(:)
    real(REAL32), intent(out) :: tau
    integer :: n
    n = size(x) + 1
    call f77_larfg(n, alpha, x, 1, tau)
end subroutine
!> Modern interface for [[f77_larfg:f77_larfg]].
!> See also: [[mfi_larfg]], [[f77_larfg]].
!> Generates the elementary Householder reflector
!> \( H = I - \tau (1, v)^T (1, v) \) ( \( (1, v)^H \) for complex types)
!> such that \( H (\alpha, x)^T = (\beta, 0)^T \) for real types and
!> \( H^H (\alpha, x)^T = (\beta, 0)^T \) for complex ones. `alpha` and `x`
!> are overwritten and `tau` receives the reflector scalar.
!>
!> The vector length is `n = size(x) + 1` and `incx` is 1. For `n = 1`
!> (empty `x`) LAPACK returns `tau = 0` and leaves `alpha` unchanged.
pure subroutine mfi_dlarfg(alpha, x, tau)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: alpha
    real(REAL64), intent(inout) :: x(:)
    real(REAL64), intent(out) :: tau
    integer :: n
    n = size(x) + 1
    call f77_larfg(n, alpha, x, 1, tau)
end subroutine
!> Modern interface for [[f77_larfg:f77_larfg]].
!> See also: [[mfi_larfg]], [[f77_larfg]].
!> Generates the elementary Householder reflector
!> \( H = I - \tau (1, v)^T (1, v) \) ( \( (1, v)^H \) for complex types)
!> such that \( H (\alpha, x)^T = (\beta, 0)^T \) for real types and
!> \( H^H (\alpha, x)^T = (\beta, 0)^T \) for complex ones. `alpha` and `x`
!> are overwritten and `tau` receives the reflector scalar.
!>
!> The vector length is `n = size(x) + 1` and `incx` is 1. For `n = 1`
!> (empty `x`) LAPACK returns `tau = 0` and leaves `alpha` unchanged.
pure subroutine mfi_clarfg(alpha, x, tau)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: alpha
    complex(REAL32), intent(inout) :: x(:)
    complex(REAL32), intent(out) :: tau
    integer :: n
    n = size(x) + 1
    call f77_larfg(n, alpha, x, 1, tau)
end subroutine
!> Modern interface for [[f77_larfg:f77_larfg]].
!> See also: [[mfi_larfg]], [[f77_larfg]].
!> Generates the elementary Householder reflector
!> \( H = I - \tau (1, v)^T (1, v) \) ( \( (1, v)^H \) for complex types)
!> such that \( H (\alpha, x)^T = (\beta, 0)^T \) for real types and
!> \( H^H (\alpha, x)^T = (\beta, 0)^T \) for complex ones. `alpha` and `x`
!> are overwritten and `tau` receives the reflector scalar.
!>
!> The vector length is `n = size(x) + 1` and `incx` is 1. For `n = 1`
!> (empty `x`) LAPACK returns `tau = 0` and leaves `alpha` unchanged.
pure subroutine mfi_zlarfg(alpha, x, tau)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: alpha
    complex(REAL64), intent(inout) :: x(:)
    complex(REAL64), intent(out) :: tau
    integer :: n
    n = size(x) + 1
    call f77_larfg(n, alpha, x, 1, tau)
end subroutine
end module

