module mfi_lapack_laqge
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LAQGE.
!> Supports s, d, c, z.
!> See also:
!> [[f77_laqge:slaqge]], [[f77_laqge:dlaqge]], [[f77_laqge:claqge]], [[f77_laqge:zlaqge]].
interface mfi_laqge
    module procedure :: mfi_slaqge
    module procedure :: mfi_dlaqge
    module procedure :: mfi_claqge
    module procedure :: mfi_zlaqge
end interface

contains

!> Modern interface for [[f77_laqge:f77_laqge]].
!> See also: [[mfi_laqge]], [[f77_laqge]].
!> Equilibrates a general M-by-N matrix `a` in place using row and column
!> scaling factors `r` (length M) and `c` (length N), as returned by
!> `?geequ`. `rowcnd`, `colcnd` and `amax` (from `?geequ`) control which
!> scaling is applied.
!>
!> `equed` (optional) reports the equilibration actually performed:
!> `'N'` none, `'R'` rows, `'C'` columns, `'B'` both. Invalid input
!> (short `r`/`c`) is ignored.
pure subroutine mfi_slaqge(a, r, c, rowcnd, colcnd, amax, equed)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: r(:)
    real(REAL32), intent(in) :: c(:)
    real(REAL32), intent(in) :: rowcnd
    real(REAL32), intent(in) :: colcnd
    real(REAL32), intent(in) :: amax
    character, intent(out), optional :: equed
    character :: local_equed
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    local_equed = 'N'
    if (size(r) < m .or. size(c) < n) then
        if (present(equed)) equed = local_equed
        return
    end if
    call f77_laqge(m, n, a, lda, r, c, rowcnd, colcnd, amax, local_equed)
    if (present(equed)) equed = local_equed
end subroutine
!> Modern interface for [[f77_laqge:f77_laqge]].
!> See also: [[mfi_laqge]], [[f77_laqge]].
!> Equilibrates a general M-by-N matrix `a` in place using row and column
!> scaling factors `r` (length M) and `c` (length N), as returned by
!> `?geequ`. `rowcnd`, `colcnd` and `amax` (from `?geequ`) control which
!> scaling is applied.
!>
!> `equed` (optional) reports the equilibration actually performed:
!> `'N'` none, `'R'` rows, `'C'` columns, `'B'` both. Invalid input
!> (short `r`/`c`) is ignored.
pure subroutine mfi_dlaqge(a, r, c, rowcnd, colcnd, amax, equed)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: r(:)
    real(REAL64), intent(in) :: c(:)
    real(REAL64), intent(in) :: rowcnd
    real(REAL64), intent(in) :: colcnd
    real(REAL64), intent(in) :: amax
    character, intent(out), optional :: equed
    character :: local_equed
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    local_equed = 'N'
    if (size(r) < m .or. size(c) < n) then
        if (present(equed)) equed = local_equed
        return
    end if
    call f77_laqge(m, n, a, lda, r, c, rowcnd, colcnd, amax, local_equed)
    if (present(equed)) equed = local_equed
end subroutine
!> Modern interface for [[f77_laqge:f77_laqge]].
!> See also: [[mfi_laqge]], [[f77_laqge]].
!> Equilibrates a general M-by-N matrix `a` in place using row and column
!> scaling factors `r` (length M) and `c` (length N), as returned by
!> `?geequ`. `rowcnd`, `colcnd` and `amax` (from `?geequ`) control which
!> scaling is applied.
!>
!> `equed` (optional) reports the equilibration actually performed:
!> `'N'` none, `'R'` rows, `'C'` columns, `'B'` both. Invalid input
!> (short `r`/`c`) is ignored.
pure subroutine mfi_claqge(a, r, c, rowcnd, colcnd, amax, equed)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: r(:)
    real(REAL32), intent(in) :: c(:)
    real(REAL32), intent(in) :: rowcnd
    real(REAL32), intent(in) :: colcnd
    real(REAL32), intent(in) :: amax
    character, intent(out), optional :: equed
    character :: local_equed
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    local_equed = 'N'
    if (size(r) < m .or. size(c) < n) then
        if (present(equed)) equed = local_equed
        return
    end if
    call f77_laqge(m, n, a, lda, r, c, rowcnd, colcnd, amax, local_equed)
    if (present(equed)) equed = local_equed
end subroutine
!> Modern interface for [[f77_laqge:f77_laqge]].
!> See also: [[mfi_laqge]], [[f77_laqge]].
!> Equilibrates a general M-by-N matrix `a` in place using row and column
!> scaling factors `r` (length M) and `c` (length N), as returned by
!> `?geequ`. `rowcnd`, `colcnd` and `amax` (from `?geequ`) control which
!> scaling is applied.
!>
!> `equed` (optional) reports the equilibration actually performed:
!> `'N'` none, `'R'` rows, `'C'` columns, `'B'` both. Invalid input
!> (short `r`/`c`) is ignored.
pure subroutine mfi_zlaqge(a, r, c, rowcnd, colcnd, amax, equed)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: r(:)
    real(REAL64), intent(in) :: c(:)
    real(REAL64), intent(in) :: rowcnd
    real(REAL64), intent(in) :: colcnd
    real(REAL64), intent(in) :: amax
    character, intent(out), optional :: equed
    character :: local_equed
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    local_equed = 'N'
    if (size(r) < m .or. size(c) < n) then
        if (present(equed)) equed = local_equed
        return
    end if
    call f77_laqge(m, n, a, lda, r, c, rowcnd, colcnd, amax, local_equed)
    if (present(equed)) equed = local_equed
end subroutine
end module

