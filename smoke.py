from streamlit.testing.v1 import AppTest
a=AppTest.from_file('app.py',default_timeout=150).run()
def check():
    print(a.title[0].value if a.title else "missing", [e.value for e in a.exception], [e.value for e in a.error],flush=True)
    assert not a.exception and not a.error
check()
for page in a.radio[0].options[1:]:
    a.radio(key='page').set_value(page).run()
    check()
    if page=="Transit detection":
        a.button[0].click().run()
        check()
        print(a.session_state["analysis"]["fits"],flush=True)
    if page=="Injection & recovery":
        a.number_input[1].set_value(2)
        a.button[0].click().run()
        check()
    if page=="Scientific reports" and __import__("pathlib").Path("src/reporting.py").exists():
        a.button[0].click().run()
        check()
