function getByteSize(this) 
   props = properties(this); 
   totSize = 0; 
   
   for ii=1:length(props) 
      currentProperty = getfield(this, char(props(ii))); 
      s = whos('currentProperty'); 
      fprintf(char(props(ii)) + ": %.2f Mb\n", s.bytes/1024/1024);
      totSize = totSize + s.bytes; 
   end
  
   fprintf('TOTAL: %.2f Mb\n', totSize/1024/1024); 
end