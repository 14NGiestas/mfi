module mfi_lapack_gtts2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GTTS2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gtts2:sgtts2]], [[f77_gtts2:dgtts2]], [[f77_gtts2:cgtts2]], [[f77_gtts2:zgtts2]].
interface mfi_gtts2
    module procedure :: mfi_sgtts2
    module procedure :: mfi_dgtts2
    module procedure :: mfi_cgtts2
    module procedure :: mfi_zgtts2
end interface

contains

!> Modern interface for [[f77_gtts2:f77_gtts2]].
!> See also: [[mfi_gtts2]], [[f77_gtts2]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`) or \( A^H X = B \) (`trans='C'`; equivalent to `T` for real
!> types) using the LU factorization computed by [[mfi_gttrf]].
pure subroutine mfi_sgtts2(dl, d, du, du2, ipiv, b, trans)
    real(REAL32), intent(in) :: dl(:)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: du(:)
    real(REAL32), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, ldb, itrans
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    select case (local_trans)
    case ('N','n')
        itrans = 0
    case ('T','t')
        itrans = 1
    case ('C','c')
        itrans = 2
    case default
        error stop "mfi_sgtts2: invalid trans"
    end select
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < n) then
        error stop "mfi_sgtts2: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_gtts2(itrans, n, nrhs, dl, d, du, du2, ipiv, b, ldb)
end subroutine
!> Modern interface for [[f77_gtts2:f77_gtts2]].
!> See also: [[mfi_gtts2]], [[f77_gtts2]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`) or \( A^H X = B \) (`trans='C'`; equivalent to `T` for real
!> types) using the LU factorization computed by [[mfi_gttrf]].
pure subroutine mfi_dgtts2(dl, d, du, du2, ipiv, b, trans)
    real(REAL64), intent(in) :: dl(:)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: du(:)
    real(REAL64), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, ldb, itrans
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    select case (local_trans)
    case ('N','n')
        itrans = 0
    case ('T','t')
        itrans = 1
    case ('C','c')
        itrans = 2
    case default
        error stop "mfi_dgtts2: invalid trans"
    end select
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < n) then
        error stop "mfi_dgtts2: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_gtts2(itrans, n, nrhs, dl, d, du, du2, ipiv, b, ldb)
end subroutine
!> Modern interface for [[f77_gtts2:f77_gtts2]].
!> See also: [[mfi_gtts2]], [[f77_gtts2]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`) or \( A^H X = B \) (`trans='C'`; equivalent to `T` for real
!> types) using the LU factorization computed by [[mfi_gttrf]].
pure subroutine mfi_cgtts2(dl, d, du, du2, ipiv, b, trans)
    complex(REAL32), intent(in) :: dl(:)
    complex(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: du(:)
    complex(REAL32), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, ldb, itrans
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    select case (local_trans)
    case ('N','n')
        itrans = 0
    case ('T','t')
        itrans = 1
    case ('C','c')
        itrans = 2
    case default
        error stop "mfi_cgtts2: invalid trans"
    end select
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < n) then
        error stop "mfi_cgtts2: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_gtts2(itrans, n, nrhs, dl, d, du, du2, ipiv, b, ldb)
end subroutine
!> Modern interface for [[f77_gtts2:f77_gtts2]].
!> See also: [[mfi_gtts2]], [[f77_gtts2]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`) or \( A^H X = B \) (`trans='C'`; equivalent to `T` for real
!> types) using the LU factorization computed by [[mfi_gttrf]].
pure subroutine mfi_zgtts2(dl, d, du, du2, ipiv, b, trans)
    complex(REAL64), intent(in) :: dl(:)
    complex(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: du(:)
    complex(REAL64), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, ldb, itrans
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    select case (local_trans)
    case ('N','n')
        itrans = 0
    case ('T','t')
        itrans = 1
    case ('C','c')
        itrans = 2
    case default
        error stop "mfi_zgtts2: invalid trans"
    end select
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < n) then
        error stop "mfi_zgtts2: invalid argument sizes"
    end if
    if (n == 0) return
    call f77_gtts2(itrans, n, nrhs, dl, d, du, du2, ipiv, b, ldb)
end subroutine
end module

