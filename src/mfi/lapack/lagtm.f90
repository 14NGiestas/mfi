module mfi_lapack_lagtm
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LAGTM.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lagtm:slagtm]], [[f77_lagtm:dlagtm]], [[f77_lagtm:clagtm]], [[f77_lagtm:zlagtm]].
interface mfi_lagtm
    module procedure :: mfi_slagtm
    module procedure :: mfi_dlagtm
    module procedure :: mfi_clagtm
    module procedure :: mfi_zlagtm
end interface

contains

!> Modern interface for [[f77_lagtm:f77_lagtm]].
!> See also: [[mfi_lagtm]], [[f77_lagtm]].
!> Performs a matrix-matrix product where `A` is a tridiagonal matrix:
!> `B := alpha * op(A) * X + beta * B`, with `op(A)` selected by `trans`
!> (`N`, `T`, or `C`; `C` is equivalent to `T` for real types).
pure subroutine mfi_slagtm(dl, d, du, x, b, alpha, beta, trans)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: dl(:)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: du(:)
    real(REAL32), intent(in) :: x(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(in) :: alpha
    real(REAL32), intent(in) :: beta
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, ldx, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(x,2)
    ldx = max(1,size(x,1))
    ldb = max(1,size(b,1))
    select case (local_trans)
    case ('N','n','T','t','C','c')
        continue
    case default
        error stop "mfi_slagtm: invalid trans"
    end select
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(x,1) < n .or. size(b,1) < n .or. size(b,2) < nrhs) then
        error stop "mfi_slagtm: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_lagtm(local_trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb)
end subroutine
!> Modern interface for [[f77_lagtm:f77_lagtm]].
!> See also: [[mfi_lagtm]], [[f77_lagtm]].
!> Performs a matrix-matrix product where `A` is a tridiagonal matrix:
!> `B := alpha * op(A) * X + beta * B`, with `op(A)` selected by `trans`
!> (`N`, `T`, or `C`; `C` is equivalent to `T` for real types).
pure subroutine mfi_dlagtm(dl, d, du, x, b, alpha, beta, trans)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: dl(:)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: du(:)
    real(REAL64), intent(in) :: x(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(in) :: alpha
    real(REAL64), intent(in) :: beta
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, ldx, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(x,2)
    ldx = max(1,size(x,1))
    ldb = max(1,size(b,1))
    select case (local_trans)
    case ('N','n','T','t','C','c')
        continue
    case default
        error stop "mfi_dlagtm: invalid trans"
    end select
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(x,1) < n .or. size(b,1) < n .or. size(b,2) < nrhs) then
        error stop "mfi_dlagtm: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_lagtm(local_trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb)
end subroutine
!> Modern interface for [[f77_lagtm:f77_lagtm]].
!> See also: [[mfi_lagtm]], [[f77_lagtm]].
!> Performs a matrix-matrix product where `A` is a tridiagonal matrix:
!> `B := alpha * op(A) * X + beta * B`, with `op(A)` selected by `trans`
!> (`N`, `T`, or `C`; `C` is equivalent to `T` for real types).
pure subroutine mfi_clagtm(dl, d, du, x, b, alpha, beta, trans)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: dl(:)
    complex(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: du(:)
    complex(REAL32), intent(in) :: x(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(in) :: alpha
    real(REAL32), intent(in) :: beta
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, ldx, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(x,2)
    ldx = max(1,size(x,1))
    ldb = max(1,size(b,1))
    select case (local_trans)
    case ('N','n','T','t','C','c')
        continue
    case default
        error stop "mfi_clagtm: invalid trans"
    end select
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(x,1) < n .or. size(b,1) < n .or. size(b,2) < nrhs) then
        error stop "mfi_clagtm: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_lagtm(local_trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb)
end subroutine
!> Modern interface for [[f77_lagtm:f77_lagtm]].
!> See also: [[mfi_lagtm]], [[f77_lagtm]].
!> Performs a matrix-matrix product where `A` is a tridiagonal matrix:
!> `B := alpha * op(A) * X + beta * B`, with `op(A)` selected by `trans`
!> (`N`, `T`, or `C`; `C` is equivalent to `T` for real types).
pure subroutine mfi_zlagtm(dl, d, du, x, b, alpha, beta, trans)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: dl(:)
    complex(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: du(:)
    complex(REAL64), intent(in) :: x(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(in) :: alpha
    real(REAL64), intent(in) :: beta
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, ldx, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(x,2)
    ldx = max(1,size(x,1))
    ldb = max(1,size(b,1))
    select case (local_trans)
    case ('N','n','T','t','C','c')
        continue
    case default
        error stop "mfi_zlagtm: invalid trans"
    end select
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(x,1) < n .or. size(b,1) < n .or. size(b,2) < nrhs) then
        error stop "mfi_zlagtm: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_lagtm(local_trans, n, nrhs, alpha, dl, d, du, x, ldx, beta, b, ldb)
end subroutine
end module

