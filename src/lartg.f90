module mfi_lapack_lartg
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LARTG.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lartg:slartg]], [[f77_lartg:dlartg]], [[f77_lartg:clartg]], [[f77_lartg:zlartg]].
interface mfi_lartg
    module procedure :: mfi_slartg
    module procedure :: mfi_dlartg
    module procedure :: mfi_clartg
    module procedure :: mfi_zlartg
end interface

contains

!> Modern interface for [[f77_lartg:f77_lartg]].
!> See also: [[mfi_lartg]], [[f77_lartg]].
!> Generates a plane rotation so that
!> \( \begin{pmatrix} c & s \\ -\bar{s} & c \end{pmatrix}
!>    \begin{pmatrix} f \\ g \end{pmatrix} =
!>    \begin{pmatrix} r \\ 0 \end{pmatrix} \).
pure subroutine mfi_slartg(f, g, c, s, r)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: f
    real(REAL32), intent(in) :: g
    real(REAL32), intent(out) :: c
    real(REAL32), intent(out) :: s
    real(REAL32), intent(out) :: r
    real(REAL32) :: local_f, local_g
    local_f = f
    local_g = g
    call f77_lartg(local_f, local_g, c, s, r)
end subroutine
!> Modern interface for [[f77_lartg:f77_lartg]].
!> See also: [[mfi_lartg]], [[f77_lartg]].
!> Generates a plane rotation so that
!> \( \begin{pmatrix} c & s \\ -\bar{s} & c \end{pmatrix}
!>    \begin{pmatrix} f \\ g \end{pmatrix} =
!>    \begin{pmatrix} r \\ 0 \end{pmatrix} \).
pure subroutine mfi_dlartg(f, g, c, s, r)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: f
    real(REAL64), intent(in) :: g
    real(REAL64), intent(out) :: c
    real(REAL64), intent(out) :: s
    real(REAL64), intent(out) :: r
    real(REAL64) :: local_f, local_g
    local_f = f
    local_g = g
    call f77_lartg(local_f, local_g, c, s, r)
end subroutine
!> Modern interface for [[f77_lartg:f77_lartg]].
!> See also: [[mfi_lartg]], [[f77_lartg]].
!> Generates a plane rotation so that
!> \( \begin{pmatrix} c & s \\ -\bar{s} & c \end{pmatrix}
!>    \begin{pmatrix} f \\ g \end{pmatrix} =
!>    \begin{pmatrix} r \\ 0 \end{pmatrix} \).
pure subroutine mfi_clartg(f, g, c, s, r)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: f
    complex(REAL32), intent(in) :: g
    real(REAL32), intent(out) :: c
    complex(REAL32), intent(out) :: s
    complex(REAL32), intent(out) :: r
    complex(REAL32) :: local_f, local_g
    local_f = f
    local_g = g
    call f77_lartg(local_f, local_g, c, s, r)
end subroutine
!> Modern interface for [[f77_lartg:f77_lartg]].
!> See also: [[mfi_lartg]], [[f77_lartg]].
!> Generates a plane rotation so that
!> \( \begin{pmatrix} c & s \\ -\bar{s} & c \end{pmatrix}
!>    \begin{pmatrix} f \\ g \end{pmatrix} =
!>    \begin{pmatrix} r \\ 0 \end{pmatrix} \).
pure subroutine mfi_zlartg(f, g, c, s, r)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: f
    complex(REAL64), intent(in) :: g
    real(REAL64), intent(out) :: c
    complex(REAL64), intent(out) :: s
    complex(REAL64), intent(out) :: r
    complex(REAL64) :: local_f, local_g
    local_f = f
    local_g = g
    call f77_lartg(local_f, local_g, c, s, r)
end subroutine
end module

