module utils

   ! General-purpose helper procedures shared across KOMODO modules.
   ! This module must not use any other KOMODO module, so that every module can use it.

   implicit none

   private

   public :: upper_case

contains

   !******************************************************************************!

   pure function upper_case(text) result(upper)

      ! Return text with ASCII letters a-z converted to upper case.

      character(len = *), intent(in) :: text
      character(len = len(text)) :: upper

      integer :: i

      upper = text
      do i = 1, len(text)
         if (text(i:i) >= 'a' .and. text(i:i) <= 'z') upper(i:i) = achar(iachar(text(i:i)) - 32)
      end do

   end function upper_case

end module utils
