suppressMessages(library(seminr))
mm <- constructs(
  composite("Image", multi_items("IMAG", 1:5)),
  composite("Expectation", multi_items("CUEX", 1:3)),
  composite("Quality", multi_items("PERQ", 1:7)),
  composite("Value", multi_items("PERV", 1:2)),
  composite("Satisfaction", multi_items("CUSA", 1:3)),
  composite("Complaints", single_item("CUSCO")),
  composite("Loyalty", multi_items("CUSL", 1:3)))
sm <- relationships(
  paths(from="Image", to=c("Expectation","Satisfaction","Loyalty")),
  paths(from="Expectation", to=c("Quality","Value","Satisfaction")),
  paths(from="Quality", to=c("Value","Satisfaction")),
  paths(from="Value", to="Satisfaction"),
  paths(from="Satisfaction", to=c("Complaints","Loyalty")),
  paths(from="Complaints", to="Loyalty"))
m <- estimate_pls(mobi, mm, sm)
s <- summary(m)
print(round(s$validity$htmt,3))
print(round(cor(m$construct_scores),3))
