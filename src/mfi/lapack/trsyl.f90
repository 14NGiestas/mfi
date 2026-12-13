module mfi_lapack_trsyl
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TRSYL.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trsyl:strsyl]], [[f77_trsyl:dtrsyl]], [[f77_trsyl:ctrsyl]], [[f77_trsyl:ztrsyl]].
interface mfi_trsyl
    module procedure :: mfi_strsyl
    module procedure :: mfi_dtrsyl
    module procedure :: mfi_ctrsyl
    module procedure :: mfi_ztrsyl
end interface

contains

!> Modern interface for [[f77_trsyl:f77_trsyl]].
!> See also: [[mfi_trsyl]], [[f77_trsyl]].
!> Solves the triangular Sylvester equation
!> \( A X + \mathrm{isgn} \, X B = \alpha C \), where `a` and `b` are
!> quasi-triangular (real) or triangular (complex) and `isgn` (`+1`
!> default) selects `+1` or `-1`.
!>
!> `trana`/`tranb` (`'N'` default) may be `'T'`/`'C'` (real; `'C'` is
!> treated as a transpose) or `'C'` (complex conjugate transpose).
!> `c` (`m x n`) is overwritten with the solution scaled by `scale`
!> (`<= 1`, returned when requested); `info` is 1 if the equation is
!> (nearly) singular.
!>
!> MFI's own error is `-1001` (invalid selector/`isgn` or `a`/`b` too
!> small).
pure subroutine mfi_strsyl(a, b, c, trana, tranb, isgn, scale, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(inout) :: c(:,:)
    character, intent(in), optional :: trana
    character :: local_trana
    character, intent(in), optional :: tranb
    character :: local_tranb
    integer, intent(in), optional :: isgn
    integer :: local_isgn
    real(REAL32), intent(out), optional :: scale
    real(REAL32) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldb, ldc, l_isgn
    m = size(c,1)
    n = size(c,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    ldc = max(1,size(c,1))
    local_scale = 1.0_wp
    if (present(isgn)) then
        l_isgn = isgn
    else
        l_isgn = 1
    end if
    if (present(trana)) then
        local_trana = trana
    else
        local_trana = 'N'
    end if
    if (present(tranb)) then
        local_tranb = tranb
    else
        local_tranb = 'N'
    end if
    if (index('NnTtCc', local_trana) == 0 .or. index('NnTtCc', local_tranb) == 0 .or. &
        (l_isgn /= 1 .and. l_isgn /= -1)) then
        local_info = -1001
    else if (size(a,1) < m .or. size(a,2) < m .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
    else
        call f77_trsyl(local_trana, local_tranb, l_isgn, m, n, a, lda, b, ldb, c, ldc, local_scale, local_info)
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trsyl', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trsyl:f77_trsyl]].
!> See also: [[mfi_trsyl]], [[f77_trsyl]].
!> Solves the triangular Sylvester equation
!> \( A X + \mathrm{isgn} \, X B = \alpha C \), where `a` and `b` are
!> quasi-triangular (real) or triangular (complex) and `isgn` (`+1`
!> default) selects `+1` or `-1`.
!>
!> `trana`/`tranb` (`'N'` default) may be `'T'`/`'C'` (real; `'C'` is
!> treated as a transpose) or `'C'` (complex conjugate transpose).
!> `c` (`m x n`) is overwritten with the solution scaled by `scale`
!> (`<= 1`, returned when requested); `info` is 1 if the equation is
!> (nearly) singular.
!>
!> MFI's own error is `-1001` (invalid selector/`isgn` or `a`/`b` too
!> small).
pure subroutine mfi_dtrsyl(a, b, c, trana, tranb, isgn, scale, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(inout) :: c(:,:)
    character, intent(in), optional :: trana
    character :: local_trana
    character, intent(in), optional :: tranb
    character :: local_tranb
    integer, intent(in), optional :: isgn
    integer :: local_isgn
    real(REAL64), intent(out), optional :: scale
    real(REAL64) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldb, ldc, l_isgn
    m = size(c,1)
    n = size(c,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    ldc = max(1,size(c,1))
    local_scale = 1.0_wp
    if (present(isgn)) then
        l_isgn = isgn
    else
        l_isgn = 1
    end if
    if (present(trana)) then
        local_trana = trana
    else
        local_trana = 'N'
    end if
    if (present(tranb)) then
        local_tranb = tranb
    else
        local_tranb = 'N'
    end if
    if (index('NnTtCc', local_trana) == 0 .or. index('NnTtCc', local_tranb) == 0 .or. &
        (l_isgn /= 1 .and. l_isgn /= -1)) then
        local_info = -1001
    else if (size(a,1) < m .or. size(a,2) < m .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
    else
        call f77_trsyl(local_trana, local_tranb, l_isgn, m, n, a, lda, b, ldb, c, ldc, local_scale, local_info)
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trsyl', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trsyl:f77_trsyl]].
!> See also: [[mfi_trsyl]], [[f77_trsyl]].
!> Solves the triangular Sylvester equation
!> \( A X + \mathrm{isgn} \, X B = \alpha C \), where `a` and `b` are
!> quasi-triangular (real) or triangular (complex) and `isgn` (`+1`
!> default) selects `+1` or `-1`.
!>
!> `trana`/`tranb` (`'N'` default) may be `'T'`/`'C'` (real; `'C'` is
!> treated as a transpose) or `'C'` (complex conjugate transpose).
!> `c` (`m x n`) is overwritten with the solution scaled by `scale`
!> (`<= 1`, returned when requested); `info` is 1 if the equation is
!> (nearly) singular.
!>
!> MFI's own error is `-1001` (invalid selector/`isgn` or `a`/`b` too
!> small).
pure subroutine mfi_ctrsyl(a, b, c, trana, tranb, isgn, scale, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(inout) :: c(:,:)
    character, intent(in), optional :: trana
    character :: local_trana
    character, intent(in), optional :: tranb
    character :: local_tranb
    integer, intent(in), optional :: isgn
    integer :: local_isgn
    real(REAL32), intent(out), optional :: scale
    real(REAL32) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldb, ldc, l_isgn
    m = size(c,1)
    n = size(c,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    ldc = max(1,size(c,1))
    local_scale = 1.0_wp
    if (present(isgn)) then
        l_isgn = isgn
    else
        l_isgn = 1
    end if
    if (present(trana)) then
        local_trana = trana
    else
        local_trana = 'N'
    end if
    if (present(tranb)) then
        local_tranb = tranb
    else
        local_tranb = 'N'
    end if
    if (index('NnCc', local_trana) == 0 .or. index('NnCc', local_tranb) == 0 .or. &
        (l_isgn /= 1 .and. l_isgn /= -1)) then
        local_info = -1001
    else if (size(a,1) < m .or. size(a,2) < m .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
    else
        call f77_trsyl(local_trana, local_tranb, l_isgn, m, n, a, lda, b, ldb, c, ldc, local_scale, local_info)
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trsyl', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trsyl:f77_trsyl]].
!> See also: [[mfi_trsyl]], [[f77_trsyl]].
!> Solves the triangular Sylvester equation
!> \( A X + \mathrm{isgn} \, X B = \alpha C \), where `a` and `b` are
!> quasi-triangular (real) or triangular (complex) and `isgn` (`+1`
!> default) selects `+1` or `-1`.
!>
!> `trana`/`tranb` (`'N'` default) may be `'T'`/`'C'` (real; `'C'` is
!> treated as a transpose) or `'C'` (complex conjugate transpose).
!> `c` (`m x n`) is overwritten with the solution scaled by `scale`
!> (`<= 1`, returned when requested); `info` is 1 if the equation is
!> (nearly) singular.
!>
!> MFI's own error is `-1001` (invalid selector/`isgn` or `a`/`b` too
!> small).
pure subroutine mfi_ztrsyl(a, b, c, trana, tranb, isgn, scale, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(inout) :: c(:,:)
    character, intent(in), optional :: trana
    character :: local_trana
    character, intent(in), optional :: tranb
    character :: local_tranb
    integer, intent(in), optional :: isgn
    integer :: local_isgn
    real(REAL64), intent(out), optional :: scale
    real(REAL64) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldb, ldc, l_isgn
    m = size(c,1)
    n = size(c,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    ldc = max(1,size(c,1))
    local_scale = 1.0_wp
    if (present(isgn)) then
        l_isgn = isgn
    else
        l_isgn = 1
    end if
    if (present(trana)) then
        local_trana = trana
    else
        local_trana = 'N'
    end if
    if (present(tranb)) then
        local_tranb = tranb
    else
        local_tranb = 'N'
    end if
    if (index('NnCc', local_trana) == 0 .or. index('NnCc', local_tranb) == 0 .or. &
        (l_isgn /= 1 .and. l_isgn /= -1)) then
        local_info = -1001
    else if (size(a,1) < m .or. size(a,2) < m .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
    else
        call f77_trsyl(local_trana, local_tranb, l_isgn, m, n, a, lda, b, ldb, c, ldc, local_scale, local_info)
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trsyl', local_info)
    end if
end subroutine
end module

