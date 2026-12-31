module mfi_lapack_larnv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LARNV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_larnv:slarnv]], [[f77_larnv:dlarnv]], [[f77_larnv:clarnv]], [[f77_larnv:zlarnv]].
interface mfi_larnv
    module procedure :: mfi_slarnv
    module procedure :: mfi_dlarnv
    module procedure :: mfi_clarnv
    module procedure :: mfi_zlarnv
end interface

contains

!> Modern interface for [[f77_larnv:f77_larnv]].
!> See also: [[mfi_larnv]], [[f77_larnv]].
!> Returns a vector of random numbers from a uniform or normal distribution.
!> `idist` selects the distribution: 1 = uniform (0,1), 2 = uniform (-1,1),
!> 3 = normal (0,1). For complex types, 1-3 apply to real/imaginary parts and
!> 4 = uniform on the unit disc (`|z| < 1`), 5 = uniform on the unit circle
!> (`|z| = 1`). `iseed` is the 4-element integer seed (modified in place;
!> elements in 0..4095 and `iseed(4)` odd).
pure subroutine mfi_slarnv(idist, iseed, x)
    integer, intent(in) :: idist
    integer, intent(inout) :: iseed(4)
    real(REAL32), intent(out) :: x(:)
    integer :: n
    n = size(x)
    if (n == 0) return
    call f77_larnv(idist, iseed, n, x)
end subroutine
!> Modern interface for [[f77_larnv:f77_larnv]].
!> See also: [[mfi_larnv]], [[f77_larnv]].
!> Returns a vector of random numbers from a uniform or normal distribution.
!> `idist` selects the distribution: 1 = uniform (0,1), 2 = uniform (-1,1),
!> 3 = normal (0,1). For complex types, 1-3 apply to real/imaginary parts and
!> 4 = uniform on the unit disc (`|z| < 1`), 5 = uniform on the unit circle
!> (`|z| = 1`). `iseed` is the 4-element integer seed (modified in place;
!> elements in 0..4095 and `iseed(4)` odd).
pure subroutine mfi_dlarnv(idist, iseed, x)
    integer, intent(in) :: idist
    integer, intent(inout) :: iseed(4)
    real(REAL64), intent(out) :: x(:)
    integer :: n
    n = size(x)
    if (n == 0) return
    call f77_larnv(idist, iseed, n, x)
end subroutine
!> Modern interface for [[f77_larnv:f77_larnv]].
!> See also: [[mfi_larnv]], [[f77_larnv]].
!> Returns a vector of random numbers from a uniform or normal distribution.
!> `idist` selects the distribution: 1 = uniform (0,1), 2 = uniform (-1,1),
!> 3 = normal (0,1). For complex types, 1-3 apply to real/imaginary parts and
!> 4 = uniform on the unit disc (`|z| < 1`), 5 = uniform on the unit circle
!> (`|z| = 1`). `iseed` is the 4-element integer seed (modified in place;
!> elements in 0..4095 and `iseed(4)` odd).
pure subroutine mfi_clarnv(idist, iseed, x)
    integer, intent(in) :: idist
    integer, intent(inout) :: iseed(4)
    complex(REAL32), intent(out) :: x(:)
    integer :: n
    n = size(x)
    if (n == 0) return
    call f77_larnv(idist, iseed, n, x)
end subroutine
!> Modern interface for [[f77_larnv:f77_larnv]].
!> See also: [[mfi_larnv]], [[f77_larnv]].
!> Returns a vector of random numbers from a uniform or normal distribution.
!> `idist` selects the distribution: 1 = uniform (0,1), 2 = uniform (-1,1),
!> 3 = normal (0,1). For complex types, 1-3 apply to real/imaginary parts and
!> 4 = uniform on the unit disc (`|z| < 1`), 5 = uniform on the unit circle
!> (`|z| = 1`). `iseed` is the 4-element integer seed (modified in place;
!> elements in 0..4095 and `iseed(4)` odd).
pure subroutine mfi_zlarnv(idist, iseed, x)
    integer, intent(in) :: idist
    integer, intent(inout) :: iseed(4)
    complex(REAL64), intent(out) :: x(:)
    integer :: n
    n = size(x)
    if (n == 0) return
    call f77_larnv(idist, iseed, n, x)
end subroutine
end module

